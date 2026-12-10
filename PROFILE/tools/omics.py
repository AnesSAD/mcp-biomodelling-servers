"""Building a mutant profile from mutation and copy-number files (spec 11)."""
import logging
from dataclasses import asdict
from pathlib import Path
from typing import Annotated

from mcp.types import CallToolResult
from pydantic import Field

from mcp_biomodelling_servers.artifact_manager import (
    get_artifact_dir,
    safe_artifact_path,
)
from mcp_biomodelling_servers.structured_outputs import (
    artifact_file_summary,
    structured_report,
)

from ..app import tool
from ..contracts import NON_IDEMPOTENT, NonEmptyString, ProfileName
from ..locking import session_locked
from ..outputs import (
    CopyNumberCalls,
    MutantProfileResult,
    MutationAssignment,
    NameList,
)
from ..services.omics import build_mutant_profile as _build
from ..services.omics import write_profile_csv
from ..services.profiles import read_mapping
from ..session_manager import ensure_session
from .profile_report import coverage_line, load_fields

_SERVER_ROOT = Path(__file__).parents[1]
logger = logging.getLogger(__name__)


@tool(title="Build a mutant profile from omics files", annotations=NON_IDEMPOTENT, structured_output=True)
@session_locked
def build_mutant_profile(
    name: Annotated[ProfileName, Field(description="Name for the new profile. Names are not reusable within a session.")],
    mutations_path: NonEmptyString | None = Field(
        default=None,
        description=(
            "Mutation file in MAF format (cBioPortal data_mutations*.txt): tab-separated, with Hugo_Symbol, "
            "Tumor_Sample_Barcode and Variant_Classification columns."
        ),
    ),
    cna_path: NonEmptyString | None = Field(
        default=None,
        description=(
            "Discrete (GISTIC) copy-number matrix (cBioPortal data_CNA.txt): Hugo_Symbol, optional "
            "Entrez_Gene_Id, then one column per sample with values -2 to 2."
        ),
    ),
    mapping_path: NonEmptyString | None = Field(
        default=None,
        description=(
            "Gene-to-node mapping ('Node<TAB>GENE1,GENE2'). Omit only if the model's node names are gene symbols."
        ),
    ),
    oncokb_path: NonEmptyString | None = Field(
        default=None,
        description=(
            "Optional OncoKB annotated-variants table (columns Gene, Alteration, Mutation Effect), supplied by "
            "you under OncoKB's licence."
        ),
    ),
    drivers_path: NonEmptyString | None = Field(
        default=None,
        description=(
            "Optional cancer-driver table (';'-separated, columns gene, oncogene q-value, tsg q-value; "
            "20/20+ format)."
        ),
    ),
    symbols_path: NonEmptyString | None = Field(
        default=None,
        description=(
            "Optional HGNC table (columns Approved Symbol, Entrez Gene ID) used to bring old gene symbols of "
            "the copy-number file up to date."
        ),
    ),
    sample_id_length: int | None = Field(
        default=None,
        ge=1,
        description=(
            "Cut mutation sample IDs to this many characters so that they match the copy-number columns "
            "(15 for TCGA barcodes)."
        ),
    ),
    session_id: NonEmptyString | None = Field(
        default=None, description="Session holding the model. Omit to use the active default session."
    ),
) -> Annotated[CallToolResult, MutantProfileResult]:
    """Turn mutation and/or copy-number files into a 'mutants' profile and load it.

    Needs a loaded model: only its genes are read. Follows the original PROFILE:
    truncating mutations give 0; a variant listed in OncoKB takes its effect
    (loss 0, gain 1); otherwise a variant predicted harmful in a driver gene
    gives 1 (oncogene) or 0 (tumour suppressor); 0 wins over 1 within a gene.
    Copy number counts only +2 (1) and -2 (0). With both files, the mutation
    wins and only patients present in both are kept. Genes are then mapped to
    nodes (value kept only if all genes of a node agree). The profile is ready
    for preview_personalization and run_cohort, and is also written as a CSV.
    """
    sess = ensure_session(session_id)
    model = sess.require_model()
    if name in sess.profiles:
        raise ValueError(f"A profile named {name!r} is already loaded in this session; choose another name.")
    result = _build(
        name,
        model,
        mutations_path=mutations_path,
        cna_path=cna_path,
        mapping=read_mapping(mapping_path) if mapping_path is not None else None,
        oncokb_path=oncokb_path,
        drivers_path=drivers_path,
        symbols_path=symbols_path,
        sample_id_length=sample_id_length,
    )
    profile = result.profile
    path = safe_artifact_path(get_artifact_dir(_SERVER_ROOT, sess.session_id), f"{name}_mutants.csv")
    write_profile_csv(profile, path)
    sess.add_profile(profile)
    logger.info("PROFILE mutant profile built: %s, %d patients", name, len(profile.frame))

    report = MutantProfileResult(
        **{**load_fields(profile, sess.session_id, model), "warnings": result.warnings},
        sources=result.sources,
        mutation_patients=result.mutation_patients,
        cna_patients=result.cna_patients,
        patients_only_in_mutations=NameList.of(result.only_in_mutations),
        patients_only_in_cna=NameList.of(result.only_in_cna),
        mutations=None if result.mutations is None else MutationAssignment(**asdict(result.mutations)),
        copy_number=None if result.copy_number is None else CopyNumberCalls(**asdict(result.copy_number)),
        protein_change_column=result.protein_change_column,
        tables_not_supplied=result.tables_not_supplied,
        csv_file=artifact_file_summary(path, session_id=sess.session_id),
    )
    lines = [
        f"Mutant profile {name!r} built from {' and '.join(report.sources)}: {report.patient_count} patients, "
        f"{report.node_count} node columns. CSV: {path}",
    ]
    if report.mutations:
        counts = report.mutations
        lines.append(
            f"Mutation records of model genes: {counts.records} ({counts.truncating} truncating, "
            f"{counts.oncokb} OncoKB, {counts.driver} driver gene, {counts.unassigned} unassigned). "
            f"Patient-gene pairs with both 0 and 1, set to 0: {counts.conflicts}."
        )
    if report.copy_number:
        calls = report.copy_number
        lines.append(
            f"Copy-number calls of model genes: {calls.amplifications} amplification(s), "
            f"{calls.deep_deletions} deep deletion(s); {calls.used} gave a value."
        )
    if result.only_in_mutations or result.only_in_cna:
        lines.append(
            f"Left out: {len(result.only_in_mutations)} patient(s) only in the mutation file, "
            f"{len(result.only_in_cna)} only in the copy-number file."
        )
    lines += [
        coverage_line(report.coverage),
        *(f"WARNING: {message}" for message in report.warnings),
        f"\nNEXT STEP: call inspect_profile(name={name!r}) to review patients, or preview_personalization().",
    ]
    return structured_report("\n".join(lines), report)
