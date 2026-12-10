"""Write one patient's model, optionally treated, and its provenance (spec 08).

The exported ``.bnd``/``.cfg`` are the model a cohort or screen simulates: the same
:func:`personalize` -> :func:`apply_changes` -> :func:`apply_treatment` steps. They
are reloaded before publication, and the recorded model revision is that of the
written files, which is what a consumer computes. No profile value is shipped,
only profile hashes and the list of changes (spec 08, decision 2).
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import tempfile
from dataclasses import asdict, dataclass
from pathlib import Path

from mcp_biomodelling_servers import __version__
from mcp_biomodelling_servers.artifact_manager import safe_artifact_path
from mcp_biomodelling_servers.boolean_model import (
    model_revision,
    print_bnd_with_readouts,
    read_readouts,
)
from mcp_biomodelling_servers.handoff import (
    AppliedChange,
    HandoffNetwork,
    HandoffPackage,
    HandoffProvenance,
    MaBoSSSimulationHandoff,
    MaBoSSToProfileHandoffManifest,
    PersonalizationRecord,
    PerturbationReference,
    PhysiCellTarget,
    ProfileReference,
    ProfileToMaBoSSHandoffManifest,
    ProfileToPhysiCellHandoffManifest,
    SkippedValue,
    TreatmentReference,
    handoff_artifact,
    handoff_parameters,
    load_handoff_manifest,
    maboss_package_version,
    write_handoff_manifest,
)

from ..external import pymaboss as maboss
from .cohort import check_outputs
from .model import LoadedModel
from .personalize import apply_changes, personalize
from .profiles import Profile
from .treatments import Treatment, apply_treatment, validate_treatments

FORMATS = ("bnd_cfg", "maboss_handoff", "physicell_handoff")
_PREFIX_PART = {"bnd_cfg": "model", "maboss_handoff": "to_maboss", "physicell_handoff": "to_physicell"}
_HANDOFF_TYPES = {"maboss_handoff": "profile-to-maboss", "physicell_handoff": "profile-to-physicell"}

IDENTIFIER_NOTES = {
    "cohort_identifier": (
        "The patient ID is the cohort identifier from the profile files (e.g. a sample barcode), not "
        "personal data. Use pseudonymize=true to replace it."
    ),
    "pseudonym": "The patient ID was replaced by a pseudonym; the exported files do not contain the original.",
}


@dataclass(frozen=True)
class PatientExport:
    """What was written for one patient."""

    record: PersonalizationRecord
    bnd_path: Path
    cfg_path: Path
    manifest_path: Path | None
    provenance_path: Path | None
    handoff_type: str | None
    output_nodes: list[str]
    model_revision: str


def default_prefix(patient_id: str, export_format: str, *, treated: bool) -> str:
    stem = re.sub(r"[^A-Za-z0-9_.-]+", "-", patient_id).strip("._-") or "patient"
    suffix = ("_treated" if treated else "") + "_" + _PREFIX_PART[export_format]
    return stem[: 128 - len(suffix)] + suffix


def _reject_identifier(original_id: str, texts: dict[str, str | None]) -> None:
    """A pseudonymized export must not carry the original ID in text the caller chose."""
    pattern = re.compile(rf"(?<![A-Za-z0-9]){re.escape(original_id)}(?![A-Za-z0-9])", re.IGNORECASE)
    for name, text in texts.items():
        if text and pattern.search(text):
            raise ValueError(
                f"pseudonymize=true, but {name} contains the patient ID {original_id!r}. Change {name}."
            )


def _parent_manifest(model: LoadedModel) -> MaBoSSToProfileHandoffManifest | None:
    """The generic model's handoff, re-verified: its files must still be the ones imported."""
    if model.source_manifest_path is None:
        return None
    parent = load_handoff_manifest(model.source_manifest_path, expected_handoff_type="maboss-to-profile")
    assert isinstance(parent, MaBoSSToProfileHandoffManifest)
    return parent


def export_patient_model(
    model: LoadedModel,
    profiles: list[Profile],
    patient_id: str,
    *,
    export_format: str,
    directory: Path,
    session_id: str,
    pseudonym: str | None = None,
    prefix: str | None = None,
    rate_factor: float | None = None,
    reset_inputs_to: float | None = None,
    treatment: Treatment | None = None,
    outputs: list[str] | None = None,
    target_cell_type: str | None = None,
    biological_context: str | None = None,
) -> PatientExport:
    """Personalize, treat, write and describe one patient's model.

    Writes ``<prefix>.bnd``/``.cfg`` plus either a handoff manifest or, for
    ``bnd_cfg``, a ``<prefix>.provenance.json``. Nothing is overwritten and nothing
    is left behind on failure.
    """
    if export_format not in FORMATS:
        raise ValueError(f"format must be one of {', '.join(FORMATS)}.")
    if export_format != "physicell_handoff" and target_cell_type is not None:
        raise ValueError("target_cell_type only applies to format='physicell_handoff'.")
    if export_format == "physicell_handoff" and not target_cell_type:
        raise ValueError("format='physicell_handoff' needs target_cell_type, the PhysiCell cell type.")
    if treatment is not None:
        validate_treatments(model, [treatment])
    if outputs is not None:
        check_outputs(model, outputs)

    personalization = personalize(
        model, patient_id, profiles, rate_factor=rate_factor, reset_inputs_to=reset_inputs_to
    )
    exported_id = pseudonym or patient_id
    prefix = prefix or default_prefix(exported_id, export_format, treated=treatment is not None)
    parent = _parent_manifest(model)
    context = biological_context or (parent.biological_context if parent else None)
    if pseudonym is not None:
        # Every free text that is written: the caller's, and what is inherited.
        _reject_identifier(patient_id, {
            "artifact_prefix": prefix,
            "biological_context": context,
            "the treatment name": treatment.name if treatment else None,
            **{f"the name of profile {p.name!r}": p.name for p in profiles},
        })
    if export_format == "physicell_handoff" and not context:
        raise ValueError(
            "format='physicell_handoff' needs biological_context: the generic model has none to inherit."
        )

    simulation = apply_changes(model, personalization.changes)
    if treatment is not None:
        apply_treatment(simulation, treatment)
    if outputs is not None:
        simulation.network.set_output(outputs)

    record = PersonalizationRecord(
        patient_id=exported_id,
        patient_id_kind="pseudonym" if pseudonym else "cohort_identifier",
        generic_model_revision=model.revision,
        profiles=[ProfileReference(name=p.name, kind=p.kind, sha256=p.content_hash) for p in profiles],
        rate_factor=rate_factor,
        reset_inputs_to=reset_inputs_to,
        treatment=None if treatment is None else TreatmentReference(
            name=treatment.name,
            perturbations=[PerturbationReference(node=p.node, effect=p.effect) for p in treatment.perturbations],
        ),
        changes=[AppliedChange(**asdict(change)) for change in personalization.changes],
        skipped=[SkippedValue(**asdict(item)) for item in personalization.skipped],
    )

    names = [f"{prefix}.bnd", f"{prefix}.cfg"]
    names.append(f"{prefix}.provenance.json" if export_format == "bnd_cfg" else f"{prefix}.handoff.json")
    bnd_path, cfg_path, record_path = (safe_artifact_path(directory, name) for name in names)
    existing = [str(path) for path in (bnd_path, cfg_path, record_path) if path.exists()]
    if existing:
        raise ValueError(
            f"Refusing to overwrite {', '.join(existing)}. Choose a different artifact_prefix."
        )

    created: list[Path] = []
    try:
        with tempfile.TemporaryDirectory(dir=directory, prefix=".patient-export-") as temporary:
            staged_bnd, staged_cfg = Path(temporary) / "model.bnd", Path(temporary) / "model.cfg"
            with staged_bnd.open("w", encoding="utf-8") as out:
                print_bnd_with_readouts(simulation, model.readouts, out)
            with staged_cfg.open("w", encoding="utf-8") as out:
                simulation.print_cfg(out=out)
            written = maboss.load(str(staged_bnd), str(staged_cfg))
            if set(written.network.keys()) != set(model.nodes):
                raise RuntimeError("The written model does not reload with the same nodes.")
            readouts = read_readouts(staged_bnd, written)
            revision = model_revision(written, readouts)
            nodes = [str(node) for node in written.network.keys()]
            output_nodes = [str(node) for node in written.network.get_output()]
            for staged, destination in ((staged_bnd, bnd_path), (staged_cfg, cfg_path)):
                os.link(staged, destination)
                created.append(destination)

        if export_format == "bnd_cfg":
            _write_provenance(record_path, record, parent, model, revision, (bnd_path, cfg_path))
            created.append(record_path)
        else:
            manifest = _manifest(
                export_format, record, parent, model,
                session_id=session_id, nodes=nodes, output_nodes=output_nodes, readouts=readouts,
                revision=revision, parameters=written.param, files=(bnd_path, cfg_path),
                context=context, target_cell_type=target_cell_type,
            )
            write_handoff_manifest(record_path, manifest)
            created.append(record_path)
            load_handoff_manifest(record_path, expected_handoff_type=manifest.handoff_type)
    except BaseException:
        for path in reversed(created):
            path.unlink(missing_ok=True)
        raise

    return PatientExport(
        record=record,
        bnd_path=bnd_path,
        cfg_path=cfg_path,
        manifest_path=None if export_format == "bnd_cfg" else record_path,
        provenance_path=record_path if export_format == "bnd_cfg" else None,
        handoff_type=_HANDOFF_TYPES.get(export_format),
        output_nodes=output_nodes,
        model_revision=revision,
    )


def _digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _write_provenance(path, record, parent, model, revision, files) -> None:
    """The plain-file counterpart of a handoff manifest, for ``bnd_cfg`` exports."""
    document = {
        "schema_name": "mcp-biomodelling-patient-model",
        "schema_version": "1.0",
        "files": [{"name": item.name, "sha256": _digest(item)} for item in files],
        "model_revision": revision,
        "generic_model_handoff": None if parent is None else {
            "session_id": parent.source.session_id,
            "sha256": _digest(Path(model.source_manifest_path)),
        },
        "personalization": record.model_dump(mode="json"),
        "note": IDENTIFIER_NOTES[record.patient_id_kind],
    }
    with path.open("x", encoding="utf-8") as out:
        json.dump(document, out, indent=2)
        out.write("\n")


def _manifest(
    export_format, record, parent, model, *, session_id, nodes, output_nodes, readouts, revision,
    parameters, files, context, target_cell_type,
):
    bnd_path, cfg_path = files
    parent_file = None
    if parent is not None:
        parent_file = handoff_artifact(
            model.source_manifest_path,
            server="MaBoSS",
            session_id=parent.source.session_id,
            role="parent_manifest",
        )
    fields = {
        "source_ancestry": (parent.source_ancestry or []) if parent else [],
        "source": HandoffProvenance(
            server="PROFILE",
            session_id=session_id,
            mcp_package=HandoffPackage(name="mcp-biomodelling-servers", version=__version__),
            modelling_package=HandoffPackage(name="maboss", version=maboss_package_version()),
            operation="export_patient_model",
        ),
        "lineage": [*parent.lineage, parent.source] if parent else [],
        "biological_context": context,
        "network": HandoffNetwork(
            nodes=nodes,
            output_nodes=output_nodes,
            renamed_nodes=list(parent.network.renamed_nodes) if parent else [],
            node_renames=dict(parent.network.node_renames) if parent else {},
            duplicate_rules_removed=list(parent.network.duplicate_rules_removed) if parent else [],
        ),
        "bnd_file": handoff_artifact(bnd_path, server="PROFILE", session_id=session_id, role="maboss_bnd"),
        "cfg_file": handoff_artifact(cfg_path, server="PROFILE", session_id=session_id, role="maboss_cfg"),
        "parent_manifest": parent_file,
        "model_revision": revision,
        "readouts": readouts,
        "personalization": record,
    }
    if export_format == "maboss_handoff":
        return ProfileToMaBoSSHandoffManifest(**fields)
    treatment = record.treatment.name if record.treatment else "none"
    return ProfileToPhysiCellHandoffManifest(
        **fields,
        simulation=MaBoSSSimulationHandoff(
            parameters=handoff_parameters(parameters),
            simulation_summary=(
                f"Patient-specific model personalized by PROFILE (treatment: {treatment}). "
                "Not simulated at export."
            ),
        ),
        target=PhysiCellTarget(cell_type=target_cell_type),
    )
