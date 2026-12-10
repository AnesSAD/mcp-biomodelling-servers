"""PROFILE MCP server: personalize a generic Boolean model per patient.

Implemented so far (specs 01-06 and 09, base): sessions, model loading and
inspection, patient profiles, personalization, cohort runs and results, and
treatment screening, and handoffs with MaBoSS and PhysiCell (spec 08).
"""
import logging
import math
import os
import tempfile
from pathlib import Path
from typing import Annotated

from mcp.types import CallToolResult
from pydantic import Field

from mcp_biomodelling_servers.artifact_manager import (
    clean_artifacts,
    get_artifact_dir,
    list_artifacts,
    write_session_meta,
)
from mcp_biomodelling_servers.artifact_manager import (
    list_artifact_sessions as _list_artifact_sessions_on_disk,
)
from mcp_biomodelling_servers.boolean_model import inspect_nodes
from mcp_biomodelling_servers.handoff import (
    MaBoSSToProfileHandoffManifest,
    handoff_artifact,
    load_handoff_manifest,
    verify_handoff_artifact,
)
from mcp_biomodelling_servers.handoff_bundle import HandoffBundle, resolve_handoff_source
from mcp_biomodelling_servers.inline_sources import resolve_source_path
from mcp_biomodelling_servers.structured_outputs import (
    ArtifactSessionSummary,
    artifact_file_summary,
    structured_report,
)

from .app import mcp, tool
from .contracts import (
    DESTRUCTIVE as _DESTRUCTIVE_TOOL,
)
from .contracts import (
    IDEMPOTENT as _IDEMPOTENT_TOOL,
)
from .contracts import (
    IDEMPOTENT_DESTRUCTIVE as _IDEMPOTENT_DESTRUCTIVE_TOOL,
)
from .contracts import (
    NON_IDEMPOTENT as _NON_IDEMPOTENT_TOOL,
)
from .contracts import (
    READ_ONLY as _READ_ONLY_TOOL,
)
from .contracts import (
    NonEmptyString,
    ProfileName,
)
from .guidance import PROFILE_AGENT_MANUAL, PROFILE_SERVER_INSTRUCTIONS
from .locking import session_locked as _session_locked
from .outputs import (
    PERSONALIZATION_METHOD,
    PROFILE_KIND,
    ChangeRecord,
    CoverageSummary,
    HandoffModelLoadResult,
    IgnoredColumn,
    MappingSummary,
    ModelInspectionResult,
    ModelLoadResult,
    NameList,
    NodeDetail,
    PatientRecord,
    PersonalizationPreview,
    ProfileArtifactCleanupResult,
    ProfileArtifactFileListResult,
    ProfileArtifactSessionListResult,
    ProfileInspectionResult,
    ProfileListEntry,
    ProfileListResult,
    ProfileLoadResult,
    ProfileRef,
    ProfileSessionListResult,
    ProfileSessionSummary,
    ProfileSummary,
    SkippedRecord,
    UnknownColumn,
)
from .services.model import LoadedModel, NodeInfo
from .services.model import load_model as _load_model
from .services.personalize import METHODS as _METHODS
from .services.personalize import personalize as _personalize
from .services.profiles import (
    Profile,
    build_profile,
    patient_intersection,
    read_mapping,
    read_table,
)
from .session_manager import ensure_session, session_manager
from .tools import cohort as _cohort_tools  # noqa: F401  (registers the cohort tools)
from .tools import (
    handoffs as _handoff_tools,  # noqa: F401  (registers the export and bundle tools)
)
from .tools import (
    results as _results_tools,  # noqa: F401  (registers the results tools)
)
from .tools import (
    screens as _screens_tools,  # noqa: F401  (registers the treatment screening tools)
)
from .tools import (
    resources as _resources,  # noqa: F401  (registers the session resources)
)
from .tools.guidance import (  # noqa: F401  (registers the prompt and resources)
    profile_agent_manual_resource,
    profile_workflow_prompt,
)

__all__ = [
    "PROFILE_AGENT_MANUAL",
    "PROFILE_SERVER_INSTRUCTIONS",
    "mcp",
    "profile_agent_manual_resource",
    "profile_workflow_prompt",
]

logger = logging.getLogger(__name__)

_SERVER_ROOT = Path(__file__).parent
MAX_INSPECTED_NODES = 25
MAX_PAGE_SIZE = 100


# ---------------------------------------------------------------------------
# Session management tools
# ---------------------------------------------------------------------------


@tool(
    title="Create PROFILE session",
    annotations=_NON_IDEMPOTENT_TOOL,
    structured_output=True,
)
def create_session(
    set_as_default: bool = Field(
        default=True,
        description="When True (default), the new session becomes the active default for subsequent calls.",
    ),
    label: str | None = Field(
        default=None,
        description="Optional human-readable label (e.g. 'Fumia METABRIC'). Stored on disk so the session can be rediscovered after a restart.",
    ),
) -> str:
    """Create a new PROFILE session (one per generic model).

    Returns the session ID (UUID) to pass to the other tools when several
    sessions are active.
    """
    with session_manager.create_session_scope(set_as_default=set_as_default) as session:
        sid = session.session_id
        write_session_meta(_SERVER_ROOT, sid, server_name="PROFILE", label=label)
    label_info = f" ({label})" if label else ""
    return (
        f"Session created: {sid}{label_info}"
        + (" (set as default)" if set_as_default else "")
        + "\n\nNEXT STEP: call load_model() to load the generic MaBoSS model."
    )


@tool(
    title="List PROFILE sessions",
    annotations=_READ_ONLY_TOOL,
    structured_output=True,
)
def list_sessions() -> Annotated[CallToolResult, ProfileSessionListResult]:
    """List all active PROFILE sessions with their model status."""
    sessions = session_manager.list_sessions()
    payload = ProfileSessionListResult(
        server="PROFILE",
        count=len(sessions),
        sessions=[
            ProfileSessionSummary(
                session_id=sid,
                created_at=info["created_at"],
                last_accessed=info["last_accessed"],
                is_default=info["is_default"],
                has_model=info["has_model"],
                node_count=info["node_count"],
                model_revision=info["model_revision"],
                profile_count=info["profile_count"],
            )
            for sid, info in sessions.items()
        ],
    )
    if not sessions:
        return structured_report("No active sessions. Call create_session() to start one.", payload)
    lines = ["## PROFILE Sessions\n"]
    for sid, info in sessions.items():
        default_marker = " **(default)**" if info["is_default"] else ""
        model = f"{info['node_count']} nodes, revision {info['model_revision'][:12]}" if info["has_model"] else "no model"
        lines.append(f"- **{sid}**{default_marker}: {model}; {info['profile_count']} profile(s)")
    return structured_report("\n".join(lines), payload)


@tool(
    title="List PROFILE artifact sessions",
    annotations=_READ_ONLY_TOOL,
    structured_output=True,
)
def list_artifact_sessions() -> Annotated[CallToolResult, ProfileArtifactSessionListResult]:
    """List PROFILE sessions that have artifact files on disk, including past server runs."""
    sessions = _list_artifact_sessions_on_disk(_SERVER_ROOT, server_name="PROFILE")
    payload = ProfileArtifactSessionListResult(
        server="PROFILE",
        count=len(sessions),
        sessions=[
            ArtifactSessionSummary(
                artifact_directory=session.get("artifact_directory"),
                legacy=bool(session.get("legacy", False)),
                session_id=str(session["session_id"]),
                server=str(session.get("server") or "unknown"),
                label=str(session["label"]) if session.get("label") else None,
                created_at=str(session["created_at"]) if session.get("created_at") else None,
                files=[str(filename) for filename in session.get("files", [])],
            )
            for session in sessions
        ],
    )
    if not sessions:
        return structured_report("No artifact sessions found on disk.", payload)
    lines = ["## PROFILE Artifact Sessions (on disk)\n"]
    for item in sessions:
        label = item.get("label") or ""
        lines.append(f"- **{item['session_id']}**" + (f" ({label})" if label else ""))
        files = item.get("files", [])
        lines.append(f"  Files: {', '.join(files) if files else '(none)'}")
    return structured_report("\n".join(lines), payload)


@tool(
    title="Set default PROFILE session",
    annotations=_IDEMPOTENT_TOOL,
    structured_output=True,
)
def set_default_session(
    session_id: Annotated[NonEmptyString, Field(description="ID of the session to set as the active default.")],
) -> str:
    """Set the default session used when session_id is omitted in other tools."""
    if session_manager.set_default(session_id):
        return f"Default session set to: {session_id}"
    raise ValueError(f"Session not found: {session_id}")


@tool(
    title="Delete PROFILE session",
    annotations=_DESTRUCTIVE_TOOL,
    structured_output=True,
)
def delete_session(
    session_id: Annotated[NonEmptyString, Field(description="ID of the session to delete.")],
    clean_files: bool = Field(
        default=True,
        description="When True (default), also remove all artifact files for this session.",
    ),
) -> str:
    """Delete a PROFILE session and optionally its artifact files."""
    session = session_manager.get_session(session_id)
    if session is None or not session_manager.delete_session(session_id):
        raise ValueError(f"Session not found: {session_id}")
    session.cancel_runs(wait=True)  # background runs write into the session's files
    removed = clean_artifacts(_SERVER_ROOT, session.session_id) if clean_files else 0
    return f"Session {session.session_id} deleted." + (f" Removed {removed} artifact file(s)." if clean_files else "")


# ---------------------------------------------------------------------------
# Model tools
# ---------------------------------------------------------------------------


def _read_source(path: str | None, text: str | None, *, suffix: str, art_dir: Path, name: str) -> str | None:
    """Return a readable file path from a path or inline text, checking it exists."""
    resolved = resolve_source_path(
        path, text, artifact_dir=art_dir, suffix=suffix, path_name=f"{name}_path", text_name=f"{name}_text"
    )
    if resolved is not None and not Path(resolved).is_file():
        raise ValueError(
            f"{name}_path {resolved!r} is not a readable file. If this server cannot see "
            f"your files (sandboxed host), pass the content as {name}_text instead."
        )
    return resolved


def _warnings(model: LoadedModel) -> list[str]:
    warnings = []
    without = model.without_rate_parameters
    if without:
        warnings.append(
            f"{len(without)} node(s) have no $u_X/$d_X rate parameters: they can receive "
            "initial conditions but not rate-based personalization or mutants."
        )
    if model.graph.unparsed:
        warnings.append(
            f"The logic of {len(model.graph.unparsed)} node(s) could not be parsed; they have "
            "no derived regulators (see unparsed_rules)."
        )
    if model.dual_regulations:
        warnings.append(
            f"{len(model.dual_regulations)} node(s) have dual regulators (non-monotone logic): "
            "the role of those regulators is ambiguous for rates_advanced."
        )
    if any(info.regulation and info.regulation.method == "syntactic" for info in model.nodes.values()):
        warnings.append(
            "Some rules have more than 20 variables; their regulators come from the signs of "
            "each occurrence and may overstate dual roles."
        )
    if model.readouts:
        warnings.append(
            f"{len(model.readouts)} node(s) are MaBoSS summary readouts "
            f"({', '.join(model.readouts)}); personalization treats them like any other node."
        )
    if not model.declared_outputs:
        warnings.append(
            "The .cfg declares no output node. Choose output nodes before simulating "
            "(see suggested_output_nodes)."
        )
    return warnings


def _model_report(session_id: str, model: LoadedModel) -> ModelLoadResult:
    edge_count = sum(len(r.regulators) for r in model.graph.by_node.values())
    return ModelLoadResult(
        server="PROFILE",
        session_id=session_id,
        model_revision=model.revision,
        bnd_path=model.bnd_path,
        cfg_path=model.cfg_path,
        node_count=len(model.nodes),
        edge_count=edge_count,
        graph_source=model.graph.source,
        input_nodes=NameList.of(model.names(kind="input")),
        constant_nodes=NameList.of(model.names(kind="constant")),
        declared_output_nodes=NameList.of(model.declared_outputs),
        suggested_output_nodes=NameList.of(model.dead_ends),
        nodes_without_rate_parameters=NameList.of(model.without_rate_parameters),
        nodes_with_dual_regulators=NameList.of(list(model.dual_regulations)),
        unparsed_rules=dict(model.graph.unparsed),
        settings=model.settings,
        warnings=_warnings(model),
    )


def _report_text(report: ModelLoadResult) -> str:
    def names(label: str, items: NameList) -> str:
        shown = ", ".join(items.names) if items.names else "none"
        more = f" … (+{items.total - len(items.names)} more)" if items.truncated else ""
        return f"- {label} ({items.total}): {shown}{more}"

    lines = [
        f"Model loaded: {report.node_count} nodes, {report.edge_count} regulatory edges "
        f"(graph from {report.graph_source}). Revision {report.model_revision[:12]}.",
        names("Input nodes", report.input_nodes),
        names("Constant nodes", report.constant_nodes),
        names("Declared outputs", report.declared_output_nodes),
        names("Suggested outputs (dead ends)", report.suggested_output_nodes),
        names("Without $u_/$d_ parameters", report.nodes_without_rate_parameters),
        names("With dual regulators", report.nodes_with_dual_regulators),
        "- Settings: " + ", ".join(f"{k}={v:g}" for k, v in report.settings.items()),
    ]
    lines += [f"WARNING: {message}" for message in report.warnings]
    lines.append(
        "\nNEXT STEP: call inspect_model() to read node details (kind, regulators, rates), "
        "then load_profile() to add patient profiles."
    )
    return "\n".join(lines)


def _require_empty_session(sess) -> None:
    if sess.model is not None:
        raise ValueError(
            "This session already holds a model. Create a new session with create_session() "
            "to load another model, so that profiles and runs refer to one model revision."
        )


def _reggraph(path: str | None, text: str | None) -> str | None:
    if path is not None and text is not None:
        raise ValueError("Provide either reggraph_path or reggraph_text, not both.")
    if path is None:
        return text
    if not Path(path).is_file():
        raise ValueError(f"reggraph_path {path!r} is not a readable file; pass reggraph_text instead.")
    return Path(path).read_text(encoding="utf-8")


@tool(
    title="Load generic model",
    annotations=_NON_IDEMPOTENT_TOOL,
    structured_output=True,
)
@_session_locked
def load_model(
    session_id: NonEmptyString | None = Field(
        default=None, description="Session to load the model into. Omit to use the active default session."
    ),
    bnd_path: NonEmptyString | None = Field(default=None, description="Path to the generic model's .bnd file."),
    cfg_path: NonEmptyString | None = Field(default=None, description="Path to the generic model's .cfg file."),
    bnd_text: str | None = Field(
        default=None, description="Content of the .bnd file, for hosts where this server cannot read your files."
    ),
    cfg_text: str | None = Field(default=None, description="Content of the .cfg file, used like bnd_text."),
    reggraph_path: NonEmptyString | None = Field(
        default=None,
        description="Optional regulatory graph file (one 'target -> player' or 'target -| player' per line) replacing the graph derived from the logic.",
    ),
    reggraph_text: str | None = Field(default=None, description="Content of the reggraph file, used like bnd_text."),
) -> Annotated[CallToolResult, ModelLoadResult]:
    """Load the generic MaBoSS model of a session and classify its nodes.

    Provide the model either as paths or as inline text. A session holds one
    model: use a new session to load another. Regulators (activators,
    inhibitors, dual) are derived from each node's logic unless a reggraph is
    given. The report lists input, constant and output nodes, suggested output
    nodes, nodes that cannot receive rate changes, and the simulation settings.
    """
    sess = ensure_session(session_id)
    _require_empty_session(sess)
    art_dir = get_artifact_dir(_SERVER_ROOT, sess.session_id)
    bnd = _read_source(bnd_path, bnd_text, suffix=".bnd", art_dir=art_dir, name="bnd")
    cfg = _read_source(cfg_path, cfg_text, suffix=".cfg", art_dir=art_dir, name="cfg")
    if bnd is None or cfg is None:
        raise ValueError("Provide both the .bnd and the .cfg of the model (as paths or as inline text).")
    model = _load_model(bnd, cfg, reggraph_text=_reggraph(reggraph_path, reggraph_text))
    sess.set_model(model)
    logger.info("PROFILE model loaded: %d nodes", len(model.nodes))
    report = _model_report(sess.session_id, model)
    return structured_report(_report_text(report), report)


@tool(
    title="Import MaBoSS handoff",
    annotations=_NON_IDEMPOTENT_TOOL,
    structured_output=True,
)
@_session_locked
def import_maboss_handoff(
    manifest_path: Annotated[
        NonEmptyString | None,
        Field(
            description=(
                "Path to a `maboss-to-profile` manifest from MaBoSS export_maboss_profile_handoff. "
                "Omit when passing handoff_bundle."
            )
        ),
    ] = None,
    session_id: NonEmptyString | None = Field(
        default=None, description="Session to load the model into. Omit to use the active default session."
    ),
    handoff_bundle: Annotated[
        HandoffBundle | None,
        Field(
            description=(
                "Object returned by MaBoSS export_handoff_bundle, for hosts where this server cannot "
                "read MaBoSS's files. Use instead of manifest_path."
            )
        ),
    ] = None,
    reggraph_path: NonEmptyString | None = Field(
        default=None, description="Optional regulatory graph file, as in load_model."
    ),
    reggraph_text: str | None = Field(default=None, description="Content of the reggraph file."),
) -> Annotated[CallToolResult, HandoffModelLoadResult]:
    """Load the generic model from a verified MaBoSS handoff, keeping its provenance.

    Checksums of the manifest's files (and of its NeKo parent, if any) are
    verified. Patient models exported from this session record this handoff as
    their parent. Like load_model, a session accepts one model.
    """
    sess = ensure_session(session_id)
    _require_empty_session(sess)
    path = resolve_handoff_source(manifest_path, handoff_bundle, expected_handoff_type="maboss-to-profile")
    manifest = load_handoff_manifest(path, expected_handoff_type="maboss-to-profile")
    assert isinstance(manifest, MaBoSSToProfileHandoffManifest)
    source_file = handoff_artifact(
        path, server="MaBoSS", session_id=manifest.source.session_id, role="parent_manifest"
    )
    reggraph = _reggraph(reggraph_path, reggraph_text)

    art_dir = get_artifact_dir(_SERVER_ROOT, sess.session_id)
    destinations = (art_dir / "handoff_model.bnd", art_dir / "handoff_model.cfg")
    with tempfile.TemporaryDirectory(dir=art_dir, prefix=".maboss-handoff-") as temporary:
        staged = [Path(temporary) / item.name for item in destinations]
        for artifact, copy_path in zip((manifest.bnd_file, manifest.cfg_file), staged, strict=True):
            copy_path.write_bytes(verify_handoff_artifact(artifact).read_bytes())
        model = _load_model(*staged, reggraph_text=reggraph)
        if set(model.nodes) != set(manifest.network.nodes):
            raise ValueError("Loaded nodes do not match the MaBoSS manifest.")
        if set(model.declared_outputs) != set(manifest.network.output_nodes):
            raise ValueError("Loaded output nodes do not match the MaBoSS manifest.")
        if model.readouts != manifest.readouts:
            raise ValueError("Loaded readout definitions do not match the MaBoSS manifest.")
        for copy_path, destination in zip(staged, destinations, strict=True):
            os.replace(copy_path, destination)
    model.bnd_path, model.cfg_path = map(str, destinations)
    model.source_manifest_path = str(Path(path).resolve())
    sess.set_model(model)
    logger.info("PROFILE model imported from MaBoSS: %d nodes", len(model.nodes))

    report = _model_report(sess.session_id, model)
    lineage = [f"{entry.server} session {entry.session_id}" for entry in (*manifest.lineage, manifest.source)]
    payload = HandoffModelLoadResult(
        **dict(report),
        source_manifest_file=source_file,
        source_session_id=manifest.source.session_id,
        lineage=lineage,
        biological_context=manifest.biological_context,
    )
    context = f"\n- Biological context: {manifest.biological_context}" if manifest.biological_context else ""
    return structured_report(
        f"Handoff verified. Provenance: {' -> '.join(lineage)}.{context}\n\n{_report_text(report)}", payload
    )


def _node_detail(model: LoadedModel, info: NodeInfo, inspected: dict) -> NodeDetail:
    regulation = info.regulation
    parameters = {}
    for key, value in inspected["parameters"].items():
        try:
            parameters[key] = float(value)
        except (TypeError, ValueError):
            continue
    return NodeDetail(
        name=info.name,
        rule=info.rule,
        kind=info.kind,
        declared_output=info.declared_output,
        has_rate_parameters=info.has_rate_parameters,
        initial_probability_on=info.initial_probability_on,
        activators=list(regulation.activators) if regulation else [],
        inhibitors=list(regulation.inhibitors) if regulation else [],
        dual_regulators=list(regulation.dual) if regulation else [],
        regulation_method=regulation.method if regulation else None,
        regulates=sorted(
            other for other, reg in model.graph.by_node.items() if info.name in reg.regulators
        ),
        rate_expressions=inspected["rate_expressions"],
        parameters=parameters,
        rule_limitation=inspected["rule_limitation"],
    )


@tool(
    title="Inspect model nodes",
    annotations=_READ_ONLY_TOOL,
    structured_output=True,
)
@_session_locked
def inspect_model(
    session_id: NonEmptyString | None = Field(
        default=None, description="Session to inspect. Omit to use the active default session."
    ),
    nodes: list[NonEmptyString] | None = Field(
        default=None,
        max_length=MAX_INSPECTED_NODES,
        description="Names of nodes to inspect (at most 25). Omit to page through all nodes.",
    ),
    kind: str | None = Field(
        default=None, description="When paging, only nodes of this kind: 'input', 'constant' or 'regulated'."
    ),
    offset: int = Field(default=0, ge=0, description="First node of the page (when 'nodes' is omitted)."),
    limit: int = Field(
        default=25, ge=1, le=MAX_PAGE_SIZE, description="Page size (when 'nodes' is omitted), at most 100."
    ),
) -> Annotated[CallToolResult, ModelInspectionResult]:
    """Read node details: kind, rule, regulators by role, rates and initial state.

    Give explicit node names, or page through the model's nodes optionally
    filtered by kind.
    """
    sess = ensure_session(session_id)
    model = sess.require_model()
    if nodes is not None:
        unknown = [name for name in nodes if name not in model.nodes]
        if unknown:
            raise ValueError(f"Unknown node(s): {', '.join(unknown)}. Page through nodes with inspect_model().")
        selected, total, start = list(dict.fromkeys(nodes)), len(set(nodes)), 0
    else:
        if kind is not None and kind not in ("input", "constant", "regulated"):
            raise ValueError("kind must be 'input', 'constant' or 'regulated'.")
        names = model.names(kind=kind)
        selected, total, start = names[offset : offset + limit], len(names), offset
    inspected = {
        record["node"]: record for record in inspect_nodes(model.simulation, selected)
    }
    details = [_node_detail(model, model.nodes[name], inspected[name]) for name in selected]
    payload = ModelInspectionResult(
        server="PROFILE",
        session_id=sess.session_id,
        model_revision=model.revision,
        total_nodes=total,
        offset=start,
        returned=len(details),
        nodes=details,
    )
    lines = [f"## Nodes {start + 1}–{start + len(details)} of {total}\n"] if details else ["No nodes match."]
    for detail in details:
        parts = [f"**{detail.name}** [{detail.kind}{', output' if detail.declared_output else ''}]"]
        for label, items in (
            ("activators", detail.activators),
            ("inhibitors", detail.inhibitors),
            ("dual", detail.dual_regulators),
        ):
            if items:
                parts.append(f"{label}: {', '.join(items)}")
        if not detail.has_rate_parameters:
            parts.append("no $u_/$d_ parameters")
        lines.append("- " + "; ".join(parts))
    if start + len(details) < total:
        lines.append(f"\nMore nodes: call inspect_model(offset={start + len(details)}).")
    return structured_report("\n".join(lines), payload)


# ---------------------------------------------------------------------------
# Profile tools (spec 02)
# ---------------------------------------------------------------------------

MAX_INSPECTED_PATIENTS = 25
MAX_REPORTED_COLUMNS = 100
LIST_LIMIT = 100


def _summary(profile: Profile) -> dict:
    return {
        "name": profile.name,
        "kind": profile.kind,
        "profile_hash": profile.content_hash,
        "patient_count": len(profile.frame),
        "node_count": profile.frame.shape[1],
        "source_column_count": profile.source_column_count,
        "aggregation": profile.aggregation,
        "ignored_column_count": len(profile.ignored_columns),
        "zero_coverage_patient_count": len(profile.zero_coverage_patients),
    }


def _coverage(profile: Profile) -> CoverageSummary:
    coverage = profile.coverage
    return CoverageSummary(
        minimum=int(coverage.min()),
        median=float(coverage.median()),
        maximum=int(coverage.max()),
        zero_coverage_patients=NameList.of(profile.zero_coverage_patients),
    )


def _coverage_line(coverage: CoverageSummary) -> str:
    return (
        f"Coverage per patient (values that change the model): min {coverage.minimum}, "
        f"median {coverage.median:g}, max {coverage.maximum}."
    )


def _mapping_summary(profile: Profile) -> MappingSummary | None:
    report = profile.mapping
    if report is None:
        return None
    return MappingSummary(
        mapped_nodes=report.mapped_nodes,
        nodes_not_in_model=NameList.of(report.nodes_not_in_model),
        nodes_without_profile_genes=NameList.of(report.nodes_without_profile_genes),
        nodes_with_missing_genes=NameList.of(report.nodes_with_missing_genes),
    )


@tool(
    title="Load patient profile",
    annotations=_NON_IDEMPOTENT_TOOL,
    structured_output=True,
)
@_session_locked
def load_profile(
    name: Annotated[ProfileName, Field(description="Name for this profile, used by later tools to refer to it. Names are not reusable within a session.")],
    kind: Annotated[
        PROFILE_KIND,
        Field(
            description=(
                "How the values will personalize the model (it fixes the allowed values): "
                "'mutants' (0, 1 or NA: node locked OFF/ON), 'init_cond' (0-1 or NA: initial "
                "probability), 'rates_basic' (0-1 or NA: the node's own rates), 'rates_advanced' "
                "(0-1 or NA: the rates of the nodes it regulates)."
            )
        ),
    ],
    session_id: NonEmptyString | None = Field(
        default=None, description="Session holding the model. Omit to use the active default session."
    ),
    csv_path: NonEmptyString | None = Field(
        default=None,
        description="Path to the profile CSV: header row, patient ID in the first column, then one column per node (or gene).",
    ),
    csv_text: str | None = Field(
        default=None, description="Content of the CSV, for hosts where this server cannot read your files."
    ),
    mapping_path: NonEmptyString | None = Field(
        default=None,
        description=(
            "Optional gene-to-node mapping file (tab-separated 'Node<TAB>GENE1,GENE2', header 'Node<TAB>HGNC.symbols'). "
            "When given, the CSV columns are gene symbols and are aggregated to nodes."
        ),
    ),
    mapping_text: str | None = Field(default=None, description="Content of the mapping file, used like csv_text."),
) -> Annotated[CallToolResult, ProfileLoadResult]:
    """Load one patient profile table and validate it against the session's model.

    The CSV has one row per patient (first column: patient ID, any header) and
    one column per model node, or per gene when a mapping is given. Missing
    values are NA, NaN or empty. Values must be in [0, 1] (0 or 1 for
    'mutants'); anything else is an error and nothing is clipped. Columns that
    are not model nodes are dropped and listed with close-name suggestions.
    With a mapping, a node's value is the mean of its genes; for 'mutants' it
    is kept only if all its genes agree (all 0 or all 1), otherwise it is NA.
    Limits: 5,000 patients, 500 columns.
    """
    sess = ensure_session(session_id)
    model = sess.require_model()
    art_dir = get_artifact_dir(_SERVER_ROOT, sess.session_id)
    csv_file = _read_source(csv_path, csv_text, suffix=".csv", art_dir=art_dir, name="csv")
    if csv_file is None:
        raise ValueError("Provide the profile as csv_path or csv_text.")
    mapping_file = _read_source(mapping_path, mapping_text, suffix=".txt", art_dir=art_dir, name="mapping")
    mapping = read_mapping(mapping_file) if mapping_file is not None else None
    profile = build_profile(name, kind, read_table(csv_file, kind), model, mapping)
    sess.add_profile(profile)
    logger.info("PROFILE profile loaded: %s (%s), %d patients", name, kind, len(profile.frame))

    coverage = _coverage(profile)
    report = ProfileLoadResult(
        **_summary(profile),
        server="PROFILE",
        session_id=sess.session_id,
        model_revision=model.revision,
        columns=NameList.of(profile.nodes),
        unknown_column_total=len(profile.unknown_columns),
        unknown_columns=[
            UnknownColumn(column=column, suggestions=suggestions)
            for column, suggestions in list(profile.unknown_columns.items())[:MAX_REPORTED_COLUMNS]
        ],
        ignored_columns=[
            IgnoredColumn(column=column, reason=reason)
            for column, reason in list(profile.ignored_columns.items())[:MAX_REPORTED_COLUMNS]
        ],
        coverage=coverage,
        mapping=_mapping_summary(profile),
        warnings=profile.warnings,
    )
    source = (
        f"{report.source_column_count} CSV columns, genes aggregated to nodes by {report.aggregation}"
        if profile.mapping
        else f"{report.source_column_count} CSV columns"
    )
    lines = [
        f"Profile {name!r} ({kind}) loaded: {report.patient_count} patients, "
        f"{report.node_count} node columns kept ({source}). Hash {report.profile_hash[:12]}.",
        _coverage_line(coverage),
        *(f"WARNING: {message}" for message in report.warnings),
        f"\nNEXT STEP: call inspect_profile(name={name!r}) to review patients, or load another profile.",
    ]
    return structured_report("\n".join(lines), report)


@tool(
    title="List patient profiles",
    annotations=_READ_ONLY_TOOL,
    structured_output=True,
)
@_session_locked
def list_profiles(
    session_id: NonEmptyString | None = Field(
        default=None, description="Session to list. Omit to use the active default session."
    ),
) -> Annotated[CallToolResult, ProfileListResult]:
    """List the profiles loaded in a session, with kinds, hashes and patient overlap.

    A cohort run only simulates patients present in every profile it combines;
    patients_outside_intersection counts, per profile, those that would be left out.
    """
    sess = ensure_session(session_id)
    profiles = list(sess.profiles.values())
    common, excluded = patient_intersection(profiles) if len(profiles) > 1 else ([], {})
    payload = ProfileListResult(
        server="PROFILE",
        session_id=sess.session_id,
        model_revision=sess.model.revision if sess.model else None,
        count=len(profiles),
        profiles=[
            ProfileListEntry(**_summary(p), patients_outside_intersection=len(excluded.get(p.name, [])))
            for p in profiles
        ],
        common_patient_count=len(common) if len(profiles) > 1 else None,
    )
    if not profiles:
        return structured_report("No profiles loaded. Call load_profile().", payload)
    lines = ["## Profiles\n"]
    for entry in payload.profiles:
        outside = f", {entry.patients_outside_intersection} outside the common set" if len(profiles) > 1 else ""
        lines.append(
            f"- **{entry.name}** ({entry.kind}): {entry.patient_count} patients, {entry.node_count} nodes, "
            f"hash {entry.profile_hash[:12]}{outside}"
        )
    if payload.common_patient_count is not None:
        lines.append(f"\nPatients present in every profile: {payload.common_patient_count}.")
    return structured_report("\n".join(lines), payload)


@tool(
    title="Inspect patient profile",
    annotations=_READ_ONLY_TOOL,
    structured_output=True,
)
@_session_locked
def inspect_profile(
    name: Annotated[NonEmptyString, Field(description="Name of a loaded profile (see list_profiles).")],
    session_id: NonEmptyString | None = Field(
        default=None, description="Session holding the profile. Omit to use the active default session."
    ),
    patients: list[NonEmptyString] | None = Field(
        default=None,
        max_length=MAX_INSPECTED_PATIENTS,
        description="Patient IDs whose values to read (at most 25). Omit to page through patients' coverage.",
    ),
    offset: int = Field(default=0, ge=0, description="First patient of the page (when 'patients' is omitted)."),
    limit: int = Field(default=25, ge=1, le=MAX_PAGE_SIZE, description="Page size (when 'patients' is omitted), at most 100."),
    column_offset: int = Field(default=0, ge=0, description="First node column of the value window (when 'patients' is given)."),
    column_limit: int = Field(
        default=MAX_REPORTED_COLUMNS, ge=1, le=MAX_PAGE_SIZE, description="Node columns in the value window, at most 100."
    ),
) -> Annotated[CallToolResult, ProfileInspectionResult]:
    """Read a loaded profile: a coverage summary, and per-patient coverage or values.

    Without 'patients' this pages through patients with their coverage. With
    'patients' it returns each patient's non-missing values over a window of
    node columns (the columns are in model order).
    """
    sess = ensure_session(session_id)
    profile = sess.get_profile(name)
    frame = profile.frame
    if patients is not None:
        unknown = [p for p in patients if p not in frame.index]
        if unknown:
            raise ValueError(f"Unknown patient(s) in profile {name!r}: {', '.join(unknown)}.")
        selected, start = list(dict.fromkeys(patients)), 0
    else:
        selected, start = profile.patients[offset : offset + limit], offset
    window = profile.nodes[column_offset : column_offset + column_limit]
    records = []
    for patient in selected:
        row = frame.loc[patient]
        values = (
            {node: float(row[node]) for node in window if not math.isnan(row[node])}
            if patients is not None
            else None
        )
        records.append(
            PatientRecord(
                patient_id=patient,
                coverage=int(profile.coverage[patient]),
                non_missing_values=int(row.notna().sum()),
                values=values,
            )
        )
    coverage = _coverage(profile)
    payload = ProfileInspectionResult(
        server="PROFILE",
        session_id=sess.session_id,
        summary=ProfileSummary(**_summary(profile)),
        coverage=coverage,
        patient_total=len(frame),
        patient_offset=start,
        column_total=frame.shape[1],
        column_offset=column_offset,
        columns_in_window=len(window),
        patients=records,
    )
    lines = [
        f"## Profile {name!r} ({profile.kind}): {len(frame)} patients, {frame.shape[1]} node columns, "
        f"hash {profile.content_hash[:12]}",
        _coverage_line(coverage),
    ]
    for record in records:
        detail = (
            ", ".join(f"{node}={value:g}" for node, value in record.values.items())
            if record.values is not None
            else ""
        )
        lines.append(f"- **{record.patient_id}**: coverage {record.coverage}" + (f"; {detail}" if detail else ""))
    if patients is None and start + len(records) < len(frame):
        lines.append(f"\nMore patients: call inspect_profile(name={name!r}, offset={start + len(records)}).")
    if patients is not None and column_offset + len(window) < frame.shape[1]:
        lines.append(f"\nMore columns: call again with column_offset={column_offset + len(window)}.")
    return structured_report("\n".join(lines), payload)


# ---------------------------------------------------------------------------
# Personalization (spec 03)
# ---------------------------------------------------------------------------


@tool(
    title="Preview a patient's personalization",
    annotations=_READ_ONLY_TOOL,
    structured_output=True,
)
@_session_locked
def preview_personalization(
    patient_id: Annotated[NonEmptyString, Field(description="Patient to personalize the model for.")],
    profiles: Annotated[
        list[NonEmptyString],
        Field(min_length=1, max_length=4, description="Names of loaded profiles to combine: at most one per kind."),
    ],
    session_id: NonEmptyString | None = Field(
        default=None, description="Session holding the model and profiles. Omit to use the active default session."
    ),
    rate_factor: float | None = Field(
        default=None,
        gt=1,
        description=(
            "Required with a rates_basic or rates_advanced profile. Rates are scaled between 1/f and f "
            "times their base value (the papers use 100)."
        ),
    ),
    reset_inputs_to: float | None = Field(
        default=None,
        ge=0,
        le=1,
        description=(
            "Reproduce the original PROFILE preparation: input nodes start at this probability of being ON "
            "(the original uses 0.5) and constant nodes at their value. Omit to keep the .cfg initial states."
        ),
    ),
    method: PERSONALIZATION_METHOD | None = Field(
        default=None, description="Only list the changes made by this method."
    ),
    offset: int = Field(default=0, ge=0, description="First change of the page."),
    limit: int = Field(default=50, ge=1, le=MAX_PAGE_SIZE, description="Page size, at most 100."),
) -> Annotated[CallToolResult, PersonalizationPreview]:
    """List every change the profiles make to the generic model for one patient. Runs no simulation.

    Methods are applied in a fixed order (reset_inputs, init_cond, rates_basic, rates_advanced,
    mutants) and each reads the value the previous ones left, so 'before' is the value at that step:
    - init_cond: initial probability of node = value.
    - rates_basic: $u_X *= f^(2v-1), $d_X /= f^(2v-1), and the initial state = v.
    - rates_advanced: $u_T scaled by the mean value of T's activators, $d_T by that of its inhibitors
      (dual regulators count as both); input nodes in the profile also take their value as initial state.
    - mutants: 0 sets $u_X = 0 (locked OFF), 1 sets $d_X = 0 (locked ON), plus the initial state.
    Values are rounded to 5 decimals. Nodes that cannot take a change (no $u_/$d_ parameters, or an
    initial state declared jointly with other nodes) are skipped and listed.
    """
    sess = ensure_session(session_id)
    model = sess.require_model()
    chosen = [sess.get_profile(name) for name in dict.fromkeys(profiles)]
    result = _personalize(model, patient_id, chosen, rate_factor=rate_factor, reset_inputs_to=reset_inputs_to)

    by_method = {m: sum(c.method == m for c in result.changes) for m in _METHODS}
    by_method = {m: n for m, n in by_method.items() if n}
    matching = [c for c in result.changes if method is None or c.method == method]
    page = matching[offset : offset + limit]
    payload = PersonalizationPreview(
        server="PROFILE",
        session_id=sess.session_id,
        model_revision=model.revision,
        patient_id=patient_id,
        profiles=[ProfileRef(name=p.name, kind=p.kind, profile_hash=p.content_hash) for p in chosen],
        rate_factor=rate_factor,
        reset_inputs_to=reset_inputs_to,
        change_total=len(matching),
        changes_by_method=by_method,
        method_filter=method,
        offset=offset,
        returned=len(page),
        changes=[ChangeRecord(**vars(c)) for c in page],
        skipped_total=len(result.skipped),
        skipped=[SkippedRecord(**vars(s)) for s in result.skipped[:LIST_LIMIT]],
        notes=result.notes,
    )

    def shown(value: float | None) -> str:
        return "undeclared" if value is None else f"{value:g}"

    counts = ", ".join(f"{m} {n}" for m, n in by_method.items()) or "none"
    lines = [
        f"## Patient {patient_id!r}: {len(result.changes)} change(s) ({counts}), {len(result.skipped)} skipped",
        "Nothing was simulated. Each 'before' is the value left by the previous step.",
    ]
    lines += [
        f"- {c.node} {c.parameter}: {shown(c.before)} → {shown(c.after)} [{c.method}]" + (f" ({c.note})" if c.note else "")
        for c in page
    ]
    if offset + len(page) < len(matching):
        lines.append(f"\nMore changes: call again with offset={offset + len(page)}.")
    lines += [f"SKIPPED {s.node} [{s.method}]: {s.reason}" for s in result.skipped[:LIST_LIMIT]]
    if len(result.skipped) > LIST_LIMIT:
        lines.append(f"… and {len(result.skipped) - LIST_LIMIT} more skipped.")
    lines += [f"NOTE: {note}" for note in result.notes]
    return structured_report("\n".join(lines), payload)


# ---------------------------------------------------------------------------
# Generated files
# ---------------------------------------------------------------------------


@tool(
    title="List PROFILE generated files",
    annotations=_READ_ONLY_TOOL,
    structured_output=True,
)
def list_generated_files(
    session_id: NonEmptyString | None = Field(
        default=None,
        description=(
            "Session whose artifact files to list. Omit for the active default "
            "session. Pass 'all' to list every session."
        ),
    ),
) -> Annotated[CallToolResult, ProfileArtifactFileListResult]:
    """List artifact files (inline model sources, exports, results) for a session or all sessions."""
    if session_id == "all":
        files = list_artifacts(_SERVER_ROOT, session_id=None)
        resolved_session_id = None
        scope = "all"
    else:
        if session_id is not None and session_manager.get_session(session_id) is None:
            resolved_session_id = session_id
            files = list_artifacts(_SERVER_ROOT, session_id=session_id)
        else:
            with session_manager.session_scope(session_id):
                sess = ensure_session(session_id)
                files = list_artifacts(_SERVER_ROOT, session_id=sess.session_id)
                resolved_session_id = sess.session_id
        scope = "session"
    text = (
        "No artifact files found."
        if not files
        else "## Generated artifact files\n\n" + "\n".join(f"- {path}" for path in files)
    )
    payload = ProfileArtifactFileListResult(
        server="PROFILE",
        scope=scope,
        session_id=resolved_session_id,
        count=len(files),
        files=[
            artifact_file_summary(
                path,
                session_id=resolved_session_id if resolved_session_id is not None else path.parent.name,
            )
            for path in files
        ],
    )
    return structured_report(text, payload)


@tool(
    title="Clean PROFILE generated files",
    annotations=_IDEMPOTENT_DESTRUCTIVE_TOOL,
    structured_output=True,
)
@_session_locked
def clean_generated_files(
    session_id: NonEmptyString | None = Field(
        default=None,
        description="Session whose artifact files to remove. Omit to use the active default session.",
    ),
) -> Annotated[CallToolResult, ProfileArtifactCleanupResult]:
    """Remove all artifact files for the given session, including cohort and screen results. The loaded model stays in memory."""
    sess = ensure_session(session_id)
    active = sess.active_runs()
    if active:
        raise ValueError(
            f"{active[0].label} {active[0].run_id} is still writing results in this session. "
            "Wait for it or cancel it first."
        )
    count = clean_artifacts(_SERVER_ROOT, sess.session_id)
    payload = ProfileArtifactCleanupResult(server="PROFILE", session_id=sess.session_id, removed_count=count)
    return structured_report(f"Removed {count} artifact file(s) for session {sess.session_id}.", payload)


if __name__ == "__main__":
    mcp.run()
