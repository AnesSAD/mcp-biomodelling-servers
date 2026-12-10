"""Exchange models with the PROFILE server (PROFILE spec 08).

``export_maboss_profile_handoff`` sends a generic model to be personalized;
``import_profile_handoff`` brings one patient's model back for inspection.
"""
import tempfile
from pathlib import Path
from typing import Annotated

from mcp.types import CallToolResult
from pydantic import Field

from mcp_biomodelling_servers import __version__
from mcp_biomodelling_servers.artifact_manager import (
    get_artifact_dir,
    safe_artifact_path,
)
from mcp_biomodelling_servers.handoff import (
    HandoffNetwork,
    HandoffPackage,
    HandoffProvenance,
    MaBoSSPatientModelImportResult,
    MaBoSSProfileHandoffExportResult,
    MaBoSSToProfileHandoffManifest,
    ProfileToMaBoSSHandoffManifest,
    handoff_artifact,
    load_handoff_manifest,
    verify_handoff_artifact,
    write_handoff_manifest,
)
from mcp_biomodelling_servers.handoff_bundle import (
    HandoffBundle,
    resolve_handoff_source,
)
from mcp_biomodelling_servers.import_lineage import write_source_export
from mcp_biomodelling_servers.structured_outputs import structured_report

from ..app import tool
from ..contracts import NON_IDEMPOTENT, HandoffArtifactPrefix, NonEmptyString
from ..external import pymaboss as maboss
from ..locking import session_locked
from ..services.artifacts import (
    link_artifact_without_overwrite,
    require_unused_artifact_paths,
    rollback_artifacts,
)
from ..services.handoff import maboss_package_version, neko_ancestry
from ..services.model import model_revision, print_bnd_with_readouts, read_readouts
from ..session_manager import ensure_session

_SERVER_ROOT = Path(__file__).parents[1]


@tool(title="Export MaBoSS handoff to PROFILE", annotations=NON_IDEMPOTENT, structured_output=True)
@session_locked
def export_maboss_profile_handoff(
    biological_context: Annotated[
        NonEmptyString | None,
        Field(description="Biological context of the model. Omit to inherit an imported NeKo handoff's."),
    ] = None,
    artifact_prefix: Annotated[
        HandoffArtifactPrefix,
        Field(description="Safe prefix for the BND, CFG and manifest. Choose a new prefix for every retained handoff."),
    ] = "maboss_to_profile",
    session_id: Annotated[
        NonEmptyString | None, Field(description="Session to export; omit to use the active default session.")
    ] = None,
) -> Annotated[CallToolResult, MaBoSSProfileHandoffExportResult]:
    """Export the session's model as a generic model for patient personalization in PROFILE.

    The current rules, rates, initial states, mutations, settings and output
    nodes are exported. No simulation result and no PhysiCell target are needed.
    Pass the manifest path to PROFILE's import_maboss_handoff.
    """
    sess = ensure_session(session_id)
    if sess.sim is None:
        raise RuntimeError("No MaBoSS simulation has been built yet. Call build_simulation first.")
    if sess.patient_import is not None:
        raise ValueError(
            "This session holds a patient model imported from PROFILE. It is already personalized, "
            "so it cannot be sent back as a generic model; export the generic model's session instead."
        )
    nodes = [str(node) for node in sess.sim.network.keys()]
    output_nodes = [str(node) for node in sess.sim.network.get_output()]
    ancestry = neko_ancestry(sess.upstream_neko_manifest_path)

    art_dir = get_artifact_dir(_SERVER_ROOT, sess.session_id)
    bnd_path, cfg_path, manifest_path = (
        safe_artifact_path(art_dir, f"{artifact_prefix}{suffix}") for suffix in (".bnd", ".cfg", ".handoff.json")
    )
    require_unused_artifact_paths([bnd_path, cfg_path, manifest_path])
    created: list[Path] = []
    try:
        with tempfile.TemporaryDirectory(dir=art_dir, prefix=".maboss-profile-export-") as temporary:
            staged_bnd, staged_cfg = Path(temporary) / "model.bnd", Path(temporary) / "model.cfg"
            with staged_bnd.open("w", encoding="utf-8") as out:
                print_bnd_with_readouts(sess, out)
            with staged_cfg.open("w", encoding="utf-8") as out:
                sess.sim.print_cfg(out=out)
            for staged, destination in ((staged_bnd, bnd_path), (staged_cfg, cfg_path)):
                link_artifact_without_overwrite(staged, destination)
                created.append(destination)
        source_ancestry = [sess.source_import] if sess.source_import else ancestry.source_ancestry
        manifest = MaBoSSToProfileHandoffManifest(
            source_ancestry=source_ancestry,
            source=HandoffProvenance(
                server="MaBoSS",
                session_id=sess.session_id,
                mcp_package=HandoffPackage(name="mcp-biomodelling-servers", version=__version__),
                modelling_package=HandoffPackage(name="maboss", version=maboss_package_version()),
                operation="export_maboss_profile_handoff",
            ),
            lineage=ancestry.lineage,
            biological_context=biological_context or ancestry.biological_context,
            network=HandoffNetwork(
                nodes=nodes,
                output_nodes=output_nodes,
                renamed_nodes=ancestry.renamed_nodes,
                node_renames=ancestry.node_renames,
                duplicate_rules_removed=ancestry.duplicate_rules_removed,
            ),
            bnd_file=handoff_artifact(bnd_path, server="MaBoSS", session_id=sess.session_id, role="maboss_bnd"),
            cfg_file=handoff_artifact(cfg_path, server="MaBoSS", session_id=sess.session_id, role="maboss_cfg"),
            parent_manifest=ancestry.parent_manifest_file,
            model_revision=model_revision(sess.sim, sess.readouts),
            readouts=sess.readouts,
        )
        write_handoff_manifest(manifest_path, manifest)
        created.append(manifest_path)
        if sess.source_import is not None:
            created.append(write_source_export(
                manifest_path, server="MaBoSS", session_id=sess.session_id,
                imports=[sess.source_import], overwrite=False))
        manifest = load_handoff_manifest(manifest_path, expected_handoff_type="maboss-to-profile")
        payload = MaBoSSProfileHandoffExportResult(
            server="MaBoSS",
            session_id=sess.session_id,
            manifest_file=handoff_artifact(
                manifest_path, server="MaBoSS", session_id=sess.session_id, role="parent_manifest"
            ),
            manifest=manifest,
        )
    except Exception:
        rollback_artifacts(created)
        raise
    return structured_report(
        "MaBoSS-to-PROFILE handoff exported successfully.\n"
        f"  Manifest: {manifest_path}\n"
        f"  Nodes: {len(nodes)}\n"
        f"  Output nodes: {len(output_nodes)}\n\n"
        "Next: pass the manifest path to PROFILE's import_maboss_handoff (or, on sandboxed hosts, the "
        "result of export_handoff_bundle).",
        payload,
    )


@tool(title="Import PROFILE patient model", annotations=NON_IDEMPOTENT, structured_output=True)
@session_locked
def import_profile_handoff(
    manifest_path: Annotated[
        NonEmptyString | None,
        Field(description="Path to a PROFILE `profile-to-maboss` manifest. Omit when passing handoff_bundle."),
    ] = None,
    artifact_prefix: Annotated[
        HandoffArtifactPrefix,
        Field(description="Safe prefix for the copied BND and CFG. Choose a new prefix for every retained import."),
    ] = "profile_import",
    session_id: Annotated[
        NonEmptyString | None,
        Field(description="Session to replace only after a complete successful import. Omit for the active session."),
    ] = None,
    handoff_bundle: Annotated[
        HandoffBundle | None,
        Field(description="Object returned by PROFILE export_handoff_bundle. Use instead of manifest_path."),
    ] = None,
) -> Annotated[CallToolResult, MaBoSSPatientModelImportResult]:
    """Verify and load one patient's personalized (and possibly treated) model from PROFILE."""
    sess = ensure_session(session_id)
    path = resolve_handoff_source(manifest_path, handoff_bundle, expected_handoff_type="profile-to-maboss")
    manifest = load_handoff_manifest(path, expected_handoff_type="profile-to-maboss")
    assert isinstance(manifest, ProfileToMaBoSSHandoffManifest)
    source_file = handoff_artifact(
        path, server="PROFILE", session_id=manifest.source.session_id, role="parent_manifest"
    )

    art_dir = get_artifact_dir(_SERVER_ROOT, sess.session_id)
    bnd_path, cfg_path = (safe_artifact_path(art_dir, f"{artifact_prefix}{suffix}") for suffix in (".bnd", ".cfg"))
    require_unused_artifact_paths([bnd_path, cfg_path])
    created: list[Path] = []
    try:
        with tempfile.TemporaryDirectory(dir=art_dir, prefix=".profile-import-") as temporary:
            staged_bnd, staged_cfg = Path(temporary) / "model.bnd", Path(temporary) / "model.cfg"
            staged_bnd.write_bytes(verify_handoff_artifact(manifest.bnd_file).read_bytes())
            staged_cfg.write_bytes(verify_handoff_artifact(manifest.cfg_file).read_bytes())
            try:
                simulation = maboss.load(str(staged_bnd), str(staged_cfg))
            except Exception as exc:
                raise RuntimeError(f"Error loading the patient model: {exc}") from exc
            if set(simulation.network.keys()) != set(manifest.network.nodes):
                raise ValueError("Loaded nodes do not match the PROFILE manifest.")
            if set(simulation.network.get_output()) != set(manifest.network.output_nodes):
                raise ValueError("Loaded output nodes do not match the PROFILE manifest.")
            readouts = read_readouts(staged_bnd, simulation)
            if readouts != manifest.readouts:
                raise ValueError("Loaded readout definitions do not match the PROFILE manifest.")
            for staged, destination in ((staged_bnd, bnd_path), (staged_cfg, cfg_path)):
                link_artifact_without_overwrite(staged, destination)
                created.append(destination)
        payload = MaBoSSPatientModelImportResult(
            server="MaBoSS",
            session_id=sess.session_id,
            source_manifest_file=source_file,
            source_manifest=manifest,
            bnd_file=handoff_artifact(bnd_path, server="MaBoSS", session_id=sess.session_id, role="maboss_bnd"),
            cfg_file=handoff_artifact(cfg_path, server="MaBoSS", session_id=sess.session_id, role="maboss_cfg"),
            nodes=list(manifest.network.nodes),
            output_nodes=list(manifest.network.output_nodes),
        )
    except Exception:
        rollback_artifacts(created)
        raise

    sess.set_simulation(simulation, str(bnd_path), str(cfg_path))
    sess.readouts = readouts
    sess.patient_import = (manifest, source_file.sha256)
    record = manifest.personalization
    treatment = record.treatment.name if record.treatment else "none"
    return structured_report(
        "PROFILE patient model loaded into MaBoSS.\n"
        f"  Patient: {record.patient_id} ({record.patient_id_kind.replace('_', ' ')})\n"
        f"  Treatment: {treatment}\n"
        f"  Changes from the generic model: {len(record.changes)}\n"
        f"  Nodes: {len(manifest.network.nodes)}; outputs: {', '.join(manifest.network.output_nodes)}\n\n"
        f"Next: inspect it with get_maboss_logical_rules, or run_simulation(session_id='{sess.session_id}').",
        payload,
    )
