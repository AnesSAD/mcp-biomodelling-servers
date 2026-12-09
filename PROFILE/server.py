"""PROFILE MCP server: personalize a generic Boolean model per patient.

Implemented so far (specs 01 and 09, base): sessions, model loading and model
inspection. Profiles, personalization, cohorts and treatments follow.
"""
import logging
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
)
from .guidance import PROFILE_AGENT_MANUAL, PROFILE_SERVER_INSTRUCTIONS
from .locking import session_locked as _session_locked
from .outputs import (
    ModelInspectionResult,
    ModelLoadResult,
    NameList,
    NodeDetail,
    ProfileArtifactCleanupResult,
    ProfileArtifactFileListResult,
    ProfileArtifactSessionListResult,
    ProfileSessionListResult,
    ProfileSessionSummary,
)
from .services.model import LoadedModel, NodeInfo
from .services.model import load_model as _load_model
from .session_manager import ensure_session, session_manager
from .tools.guidance import (  # noqa: F401  (registers the prompt and resource)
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
        lines.append(f"- **{sid}**{default_marker}: {model}")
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
    lines.append("\nNEXT STEP: call inspect_model() to read node details (kind, regulators, rates).")
    return "\n".join(lines)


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
    if sess.model is not None:
        raise ValueError(
            "This session already holds a model. Create a new session with create_session() "
            "to load another model, so that profiles and runs refer to one model revision."
        )
    art_dir = get_artifact_dir(_SERVER_ROOT, sess.session_id)
    bnd = _read_source(bnd_path, bnd_text, suffix=".bnd", art_dir=art_dir, name="bnd")
    cfg = _read_source(cfg_path, cfg_text, suffix=".cfg", art_dir=art_dir, name="cfg")
    if bnd is None or cfg is None:
        raise ValueError("Provide both the .bnd and the .cfg of the model (as paths or as inline text).")
    if reggraph_path is not None and reggraph_text is not None:
        raise ValueError("Provide either reggraph_path or reggraph_text, not both.")
    reggraph = reggraph_text
    if reggraph_path is not None:
        if not Path(reggraph_path).is_file():
            raise ValueError(f"reggraph_path {reggraph_path!r} is not a readable file; pass reggraph_text instead.")
        reggraph = Path(reggraph_path).read_text(encoding="utf-8")
    model = _load_model(bnd, cfg, reggraph_text=reggraph)
    sess.set_model(model)
    logger.info("PROFILE model loaded: %d nodes", len(model.nodes))
    report = _model_report(sess.session_id, model)
    return structured_report(_report_text(report), report)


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
    """Remove all artifact files for the given session. The loaded model stays in memory."""
    sess = ensure_session(session_id)
    count = clean_artifacts(_SERVER_ROOT, sess.session_id)
    payload = ProfileArtifactCleanupResult(server="PROFILE", session_id=sess.session_id, removed_count=count)
    return structured_report(f"Removed {count} artifact file(s) for session {sess.session_id}.", payload)


if __name__ == "__main__":
    mcp.run()
