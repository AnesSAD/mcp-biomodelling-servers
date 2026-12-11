"""Building profiles from omics files (spec 11): mutations and copy number, RNA expression."""
import logging
from dataclasses import asdict
from pathlib import Path
from typing import Annotated, Literal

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
    LIST_LIMIT,
    CopyNumberCalls,
    MutantProfileResult,
    MutationAssignment,
    NameList,
    RnaGeneCategory,
    RnaProfileEntry,
    RnaProfileResult,
)
from ..services.omics import build_mutant_profile as _build
from ..services.omics import write_profile_csv
from ..services.profiles import read_mapping
from ..services.rna import CATEGORIES, SUFFIXES
from ..services.rna import build_rna_profiles as _build_rna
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


@tool(title="Build RNA profiles from an expression matrix", annotations=NON_IDEMPOTENT, structured_output=True)
@session_locked
def build_rna_profile(
    name: Annotated[
        str,
        Field(
            pattern=r"^[A-Za-z0-9][A-Za-z0-9_.-]{0,58}$",
            description="Base name: the profiles are '<name>_norm' and '<name>_bin'. Names are not reusable.",
        ),
    ],
    expression_path: Annotated[
        NonEmptyString,
        Field(
            description=(
                "Expression matrix (cBioPortal data_mrna*.txt or data_RNA_Seq*.txt): tab-separated, Hugo_Symbol, "
                "optional Entrez_Gene_Id, then one column per sample. Give the whole matrix, not only the "
                "model's genes: the range threshold is computed over every gene."
            )
        ),
    ],
    transform: Literal["none", "log2p1"] = Field(
        default="none",
        description=(
            "'log2p1' applies log2(x + 1) to both matrices first, as the original does for RNA-seq (TCGA); "
            "'none' for values already on a log scale, such as microarrays (METABRIC)."
        ),
    ),
    reference_path: NonEmptyString | None = Field(
        default=None,
        description=(
            "Optional reference matrix in the same format (e.g. normal tissue). Categories, mixtures and "
            "thresholds are computed on it and the patients are scored against it. Omit to use the cohort itself."
        ),
    ),
    mapping_path: NonEmptyString | None = Field(
        default=None,
        description=(
            "Gene-to-node mapping ('Node<TAB>GENE1,GENE2'). Omit only if the model's node names are gene symbols."
        ),
    ),
    symbols_path: NonEmptyString | None = Field(
        default=None,
        description=(
            "Optional HGNC table (columns Approved Symbol, Entrez Gene ID) used to bring old gene symbols of "
            "the matrices up to date."
        ),
    ),
    outputs: list[Literal["normalized", "binary"]] = Field(
        default_factory=lambda: ["normalized", "binary"],
        min_length=1,
        max_length=2,
        description="Profiles to build: 'normalized' (values in [0, 1]) and/or 'binary' (0, 1 or NA).",
    ),
    normalized_kind: Literal["rates_basic", "init_cond", "rates_advanced"] = Field(
        default="rates_basic", description="Kind of the normalized profile."
    ),
    binary_kind: Literal["init_cond", "mutants"] = Field(
        default="init_cond", description="Kind of the binary profile."
    ),
    session_id: NonEmptyString | None = Field(
        default=None, description="Session holding the model. Omit to use the active default session."
    ),
) -> Annotated[CallToolResult, RnaProfileResult]:
    """Turn an RNA expression matrix into normalized and/or binary profiles and load them.

    Follows the original PROFILE. Each gene of the model is classified over the
    cohort (or the reference): Discarded (range under a tenth of the median range
    of all genes, or over 95% zeros), Bimodal (bimodality index > 1.5, dip test
    p < 0.05, excess kurtosis < 1), ZeroInf (density peak under that threshold)
    or Unimodal. Normalized: probability of the high mode (Bimodal), a sigmoid
    around the median (Unimodal), a clipped linear scale (ZeroInf). Binary: the
    mixture's confident modes (Bimodal), else values beyond one inter-quartile
    range from the quartiles; the rest is NA. Genes are then mapped to nodes
    (mean for normalized, agreement for binary). Each profile is also written
    as a CSV and is ready for preview_personalization and run_cohort.
    """
    sess = ensure_session(session_id)
    model = sess.require_model()
    names = [name + SUFFIXES[o] for o in outputs]
    taken = [n for n in names if n in sess.profiles]
    if taken:
        raise ValueError(f"Profile(s) {', '.join(map(repr, taken))} already loaded in this session; choose another name.")
    result = _build_rna(
        name,
        model,
        expression_path,
        reference_path=reference_path,
        transform=transform,
        mapping=read_mapping(mapping_path) if mapping_path is not None else None,
        symbols_path=symbols_path,
        outputs=outputs,
        normalized_kind=normalized_kind,
        binary_kind=binary_kind,
    )
    artifacts = get_artifact_dir(_SERVER_ROOT, sess.session_id)
    entries = []
    for output, profile in result.profiles.items():
        path = safe_artifact_path(artifacts, f"{profile.name}_{profile.kind}.csv")
        write_profile_csv(profile, path)
        sess.add_profile(profile)
        entries.append(
            RnaProfileEntry(
                **load_fields(profile, sess.session_id, model),
                output=output,
                csv_file=artifact_file_summary(path, session_id=sess.session_id),
            )
        )
    logger.info("PROFILE RNA profiles built: %s, %d patients", ", ".join(result.profiles), result.patient_count)

    counts = dict.fromkeys(CATEGORIES, 0)
    for criteria in result.criteria:
        counts[criteria.category] += 1
    report = RnaProfileResult(
        server="PROFILE",
        session_id=sess.session_id,
        model_revision=model.revision,
        transform=result.transform,
        patient_count=result.patient_count,
        reference_sample_count=result.reference_sample_count,
        matrix_gene_count=result.gene_count,
        range_threshold=result.range_threshold,
        category_counts=counts,
        gene_total=len(result.criteria),
        genes=[
            RnaGeneCategory(**{k: v for k, v in asdict(c).items() if k != "mixture"})
            for c in result.criteria[:LIST_LIMIT]
        ],
        genes_truncated=len(result.criteria) > LIST_LIMIT,
        genes_not_in_matrix=NameList.of(result.genes_not_in_matrix),
        genes_not_in_reference=NameList.of(result.genes_not_in_reference),
        repeated_genes=NameList.of(result.repeated_genes),
        profiles=entries,
        warnings=result.warnings,
    )
    source = "the reference matrix" if result.reference_sample_count is not None else "the cohort"
    lines = [
        f"RNA profiles from {result.patient_count} patients"
        + (f" (reference: {result.reference_sample_count} samples)" if result.reference_sample_count else "")
        + f", transform {result.transform}. Genes of the model classified on {source}: "
        + ", ".join(f"{n} {c}" for c, n in counts.items())
        + f" (range threshold {result.range_threshold:.4g} from {result.gene_count} genes).",
    ]
    if result.genes_not_in_matrix:
        lines.append(f"{len(result.genes_not_in_matrix)} gene(s) of the model are not in the matrix.")
    for entry in entries:
        lines.append(
            f"Profile {entry.name!r} ({entry.output}, kind {entry.kind}): {entry.patient_count} patients, "
            f"{entry.node_count} node columns. {coverage_line(entry.coverage)} CSV: {entry.csv_file.path}"
        )
        lines += [f"WARNING [{entry.name}]: {message}" for message in entry.warnings]
    lines += [f"WARNING: {message}" for message in result.warnings]
    lines.append(
        f"\nNEXT STEP: call inspect_profile(name={entries[0].name!r}) to review patients, "
        "or preview_personalization()."
    )
    return structured_report("\n".join(lines), report)
