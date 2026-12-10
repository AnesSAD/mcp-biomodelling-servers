"""Exports of patient models to files, MaBoSS and PhysiCell (spec 08)."""
from pathlib import Path
from typing import Annotated, Literal

from mcp.types import CallToolResult
from pydantic import Field

from mcp_biomodelling_servers.artifact_manager import artifact_bases, get_artifact_dir
from mcp_biomodelling_servers.handoff_bundle import (
    ProfileHandoffBundle,
    build_handoff_bundle,
)
from mcp_biomodelling_servers.structured_outputs import (
    artifact_file_summary,
    structured_report,
)

from ..app import tool
from ..contracts import (
    NON_IDEMPOTENT,
    READ_ONLY,
    HandoffArtifactPrefix,
    NonEmptyString,
    TreatmentInput,
)
from ..locking import session_locked
from ..outputs import NameList, PatientModelExportResult
from ..services.cohort import MAX_OUTPUTS
from ..services.export import IDENTIFIER_NOTES
from ..services.export import export_patient_model as _export
from ..session_manager import ensure_session
from .screens import to_treatment

_SERVER_ROOT = Path(__file__).parents[1]


@tool(title="Export a patient-specific model", annotations=NON_IDEMPOTENT, structured_output=True)
@session_locked
def export_patient_model(
    patient_id: Annotated[NonEmptyString, Field(description="Patient whose personalized model to export.")],
    profiles: Annotated[
        list[NonEmptyString],
        Field(min_length=1, max_length=4, description="Names of loaded profiles to combine: at most one per kind."),
    ],
    format: Annotated[
        Literal["bnd_cfg", "maboss_handoff", "physicell_handoff"],
        Field(
            description=(
                "'bnd_cfg': plain model files with a provenance JSON. 'maboss_handoff': for MaBoSS "
                "import_profile_handoff. 'physicell_handoff': for PhysiCell import_maboss_handoff."
            )
        ),
    ] = "bnd_cfg",
    session_id: NonEmptyString | None = Field(
        default=None, description="Session holding the model and profiles. Omit to use the active default session."
    ),
    treatment: Annotated[
        TreatmentInput | None,
        Field(description="Optional treatment to apply after personalization, as in screen_treatments."),
    ] = None,
    rate_factor: float | None = Field(
        default=None, gt=1, description="Required with a rates_basic or rates_advanced profile (as in the run)."
    ),
    reset_inputs_to: float | None = Field(
        default=None, ge=0, le=1, description="As in preview_personalization: use the same value as the run."
    ),
    outputs: Annotated[
        list[NonEmptyString] | None,
        Field(
            min_length=1,
            max_length=MAX_OUTPUTS,
            description="Output nodes of the exported model. Default: the generic model's declared outputs.",
        ),
    ] = None,
    target_cell_type: NonEmptyString | None = Field(
        default=None, description="PhysiCell cell type; required for format='physicell_handoff'."
    ),
    biological_context: NonEmptyString | None = Field(
        default=None,
        description="Context recorded in a handoff. Default: the imported MaBoSS handoff's (required for PhysiCell).",
    ),
    pseudonymize: bool = Field(
        default=False,
        description="Replace the patient ID by a random pseudonym in the files and their names.",
    ),
    artifact_prefix: HandoffArtifactPrefix | None = Field(
        default=None,
        description="Prefix of the written files. Default: derived from the patient ID (or pseudonym) and format.",
    ),
) -> Annotated[CallToolResult, PatientModelExportResult]:
    """Write one patient's personalized, and optionally treated, model with its provenance.

    The files are the model that cohort runs and screens simulate for this
    patient, given the same profiles, rate_factor, reset_inputs_to and
    treatment. No profile value is included, only profile hashes and the list of
    changes. Nothing is simulated and nothing is overwritten.
    """
    sess = ensure_session(session_id)
    model = sess.require_model()
    chosen = [sess.get_profile(name) for name in dict.fromkeys(profiles)]
    pseudonym = sess.pseudonym_for(patient_id) if pseudonymize else None
    export = _export(
        model,
        chosen,
        patient_id,
        export_format=format,
        directory=get_artifact_dir(_SERVER_ROOT, sess.session_id),
        session_id=sess.session_id,
        pseudonym=pseudonym,
        prefix=artifact_prefix,
        rate_factor=rate_factor,
        reset_inputs_to=reset_inputs_to,
        treatment=None if treatment is None else to_treatment(treatment),
        outputs=outputs,
        target_cell_type=target_cell_type,
        biological_context=biological_context,
    )

    def summary(path: Path | None):
        return None if path is None else artifact_file_summary(path, session_id=sess.session_id)

    record = export.record
    note = IDENTIFIER_NOTES[record.patient_id_kind]
    payload = PatientModelExportResult(
        server="PROFILE",
        session_id=sess.session_id,
        format=format,
        handoff_type=export.handoff_type,
        patient_id=record.patient_id,
        patient_id_kind=record.patient_id_kind,
        identifier_note=note,
        treatment=record.treatment.name if record.treatment else None,
        change_count=len(record.changes),
        skipped_count=len(record.skipped),
        output_nodes=NameList.of(export.output_nodes),
        model_revision=export.model_revision,
        bnd_file=summary(export.bnd_path),
        cfg_file=summary(export.cfg_path),
        manifest_file=summary(export.manifest_path),
        provenance_file=summary(export.provenance_path),
    )
    shown = f"{patient_id!r} (written as {record.patient_id!r})" if pseudonym else repr(patient_id)
    lines = [
        f"Model of patient {shown} exported: {len(record.changes)} change(s), {len(record.skipped)} skipped, "
        f"treatment: {payload.treatment or 'none'}.",
        f"  BND: {export.bnd_path}",
        f"  CFG: {export.cfg_path}",
    ]
    if export.manifest_path:
        lines.append(f"  Manifest ({export.handoff_type}): {export.manifest_path}")
    else:
        lines.append(f"  Provenance: {export.provenance_path}")
    lines.append(f"NOTE: {note}")
    if format != "bnd_cfg":
        consumer = "MaBoSS import_profile_handoff" if format == "maboss_handoff" else "PhysiCell import_maboss_handoff"
        lines.append(
            f"\nNEXT STEP: pass the manifest path to {consumer} (on sandboxed hosts, first call "
            "export_handoff_bundle)."
        )
    return structured_report("\n".join(lines), payload)


@tool(title="Export PROFILE handoff bundle", annotations=READ_ONLY, structured_output=True)
def export_handoff_bundle(
    manifest_path: Annotated[
        NonEmptyString, Field(description="Manifest path returned by export_patient_model."),
    ],
) -> ProfileHandoffBundle:
    """Pack a patient-model handoff, its parents and all referenced files into one JSON value.

    Use when MaBoSS or PhysiCell cannot read PROFILE's files (separate
    sandboxes): pass the returned object unchanged as handoff_bundle to their
    import tool. Integrity is checked again on import.
    """
    bundle = build_handoff_bundle(manifest_path, allowed_roots=artifact_bases(_SERVER_ROOT))
    if not isinstance(bundle, ProfileHandoffBundle):
        raise ValueError("This manifest was not produced by PROFILE.")
    return bundle
