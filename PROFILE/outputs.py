"""Strict structured outputs of the PROFILE tools."""
from __future__ import annotations

from typing import Literal

from pydantic import Field

from mcp_biomodelling_servers.handoff import HandoffArtifact
from mcp_biomodelling_servers.structured_outputs import (
    ActiveSessionSummary,
    ArtifactCleanupResult,
    ArtifactFileListResult,
    ArtifactFileSummary,
    ArtifactSessionSummary,
    StructuredOutputModel,
)

NAME_LIST_LIMIT = 100


class ProfileSessionSummary(ActiveSessionSummary):
    """Machine-readable status for one active PROFILE session."""

    has_model: bool
    node_count: int = Field(ge=0)
    model_revision: str | None = None
    profile_count: int = Field(ge=0)


class ProfileSessionListResult(StructuredOutputModel):
    """Structured result returned by PROFILE ``list_sessions``."""

    server: Literal["PROFILE"]
    count: int = Field(ge=0)
    sessions: list[ProfileSessionSummary]


class ProfileArtifactSessionListResult(StructuredOutputModel):
    """Structured result returned by PROFILE ``list_artifact_sessions``."""

    server: Literal["PROFILE"]
    count: int = Field(ge=0)
    sessions: list[ArtifactSessionSummary]


class ProfileArtifactFileListResult(ArtifactFileListResult):
    """Structured result returned by PROFILE ``list_generated_files``."""

    server: Literal["PROFILE"]


class ProfileArtifactCleanupResult(ArtifactCleanupResult):
    """Structured result returned by PROFILE ``clean_generated_files``."""

    server: Literal["PROFILE"]


class NameList(StructuredOutputModel):
    """A bounded list of node names with its true size."""

    total: int = Field(ge=0)
    names: list[str] = Field(max_length=NAME_LIST_LIMIT)
    truncated: bool

    @classmethod
    def of(cls, names: list[str]) -> NameList:
        return cls(
            total=len(names),
            names=names[:NAME_LIST_LIMIT],
            truncated=len(names) > NAME_LIST_LIMIT,
        )


class RuleEntry(StructuredOutputModel):
    """One interpretation rule (spec 12), with whether it is accepted and switched on."""

    id: str
    name: str
    author: Literal["user", "agent", "builtin"]
    status: Literal["active", "pending"] = Field(
        description="'pending' rules are never run: they wait for the user to accept them."
    )
    enabled: bool
    value: Literal[0, 1] = Field(description="The call the rule sets.")
    genes: NameList
    variant_classes: NameList
    except_variant_classes: NameList
    protein_changes: NameList
    predictions: list[str] = Field(max_length=2)
    driver_role: Literal["oncogene", "tumour_suppressor"] | None = None
    copy_number: Literal[2, -2] | None = None
    request: str = Field(description="The plain-language request the rule came from.")


class WorkspaceResult(StructuredOutputModel):
    """Result of ``open_workspace``."""

    server: Literal["PROFILE"]
    session_id: str
    path: str
    rules_file: str
    rule_count: int = Field(ge=0)
    pending_count: int = Field(ge=0)
    inputs: dict[str, str | int] = Field(description="Saved data files and settings, used by every preview.")


class RuleProposalResult(StructuredOutputModel):
    """Result of ``propose_rule``: the rule as stored, pending."""

    server: Literal["PROFILE"]
    session_id: str
    rule: RuleEntry
    rules_file: str
    accept_command: str = Field(description="What the user runs to accept the rule. The agent has no way to.")


class ChangeRow(StructuredOutputModel):
    """One node value a rule would change for one patient ('NA' is missing)."""

    patient: str
    node: str
    before: str
    after: str


class DisagreementRow(StructuredOutputModel):
    """A node left missing because its genes disagree: some are called 0 and some 1."""

    patient: str
    node: str
    genes: str = Field(description="The called genes and their values, e.g. 'AKT1=1, AKT2=0'.")


class RulePreviewResult(StructuredOutputModel):
    """Result of ``preview_rules``: what one rule would change. Nothing is simulated or saved."""

    server: Literal["PROFILE"]
    session_id: str
    rule_id: str
    assumes: str = Field(description="What the preview assumed about the rule, e.g. 'accepted and switched on'.")
    calls: int = Field(ge=0, description="Calls the rule makes.")
    applied: int = Field(ge=0, description="Of those, calls that are used.")
    overridden: int = Field(ge=0, description="Of those, calls beaten by Tier 1 or by a mutation value.")
    patients: NameList
    nodes: NameList
    node_change_total: int = Field(ge=0)
    node_changes: list[ChangeRow] = Field(max_length=NAME_LIST_LIMIT)
    stays_na_total: int = Field(ge=0)
    stays_na: list[DisagreementRow] = Field(max_length=NAME_LIST_LIMIT)


class RuleListResult(StructuredOutputModel):
    """Result of ``list_rules``."""

    server: Literal["PROFILE"]
    session_id: str
    rules_file: str
    total: int = Field(ge=0)
    active: int = Field(ge=0)
    pending: int = Field(ge=0)
    switched_on: int = Field(ge=0, description="Active rules that are switched on: the ones that are run.")
    rules: list[RuleEntry] = Field(max_length=NAME_LIST_LIMIT)
    truncated: bool


class ModelLoadResult(StructuredOutputModel):
    """Result of ``load_model``: how the generic model was classified."""

    server: Literal["PROFILE"]
    session_id: str
    model_revision: str
    bnd_path: str
    cfg_path: str
    node_count: int = Field(ge=0)
    edge_count: int = Field(ge=0)
    graph_source: Literal["logic", "reggraph"]
    input_nodes: NameList
    constant_nodes: NameList
    declared_output_nodes: NameList
    suggested_output_nodes: NameList = Field(
        description="Regulated nodes that no other node depends on (candidate outputs)."
    )
    nodes_without_rate_parameters: NameList
    nodes_with_dual_regulators: NameList
    unparsed_rules: dict[str, str] = Field(
        description="Nodes whose logic could not be parsed, with the reason."
    )
    settings: dict[str, float]
    warnings: list[str]


class HandoffModelLoadResult(ModelLoadResult):
    """Result of ``import_maboss_handoff``: the loaded model and where it came from."""

    source_manifest_file: HandoffArtifact
    source_session_id: str = Field(description="MaBoSS session that exported the model.")
    lineage: list[str] = Field(description="Upstream servers and sessions, oldest first.")
    biological_context: str | None = None


class PatientModelExportResult(StructuredOutputModel):
    """Result of ``export_patient_model``."""

    server: Literal["PROFILE"]
    session_id: str
    format: Literal["bnd_cfg", "maboss_handoff", "physicell_handoff"]
    handoff_type: Literal["profile-to-maboss", "profile-to-physicell"] | None
    patient_id: str = Field(description="The ID written in the export (a pseudonym when pseudonymized).")
    patient_id_kind: Literal["cohort_identifier", "pseudonym"]
    identifier_note: str
    treatment: str | None
    change_count: int = Field(ge=0)
    skipped_count: int = Field(ge=0)
    output_nodes: NameList
    model_revision: str
    bnd_file: ArtifactFileSummary
    cfg_file: ArtifactFileSummary
    manifest_file: ArtifactFileSummary | None = None
    provenance_file: ArtifactFileSummary | None = None


class NodeDetail(StructuredOutputModel):
    """One node as seen by PROFILE."""

    name: str
    rule: str
    kind: Literal["input", "constant", "regulated"]
    declared_output: bool
    has_rate_parameters: bool
    initial_probability_on: float | None
    activators: list[str]
    inhibitors: list[str]
    dual_regulators: list[str]
    regulation_method: Literal["functional", "syntactic", "reggraph"] | None = Field(
        description="How the regulators were found; null if the logic was not parsed."
    )
    regulates: list[str] = Field(description="Nodes whose regulators include this node.")
    rate_expressions: dict[str, str]
    parameters: dict[str, float]
    rule_limitation: str | None = None


class ModelInspectionResult(StructuredOutputModel):
    """Result of ``inspect_model``."""

    server: Literal["PROFILE"]
    session_id: str
    model_revision: str
    total_nodes: int = Field(ge=0)
    offset: int = Field(ge=0)
    returned: int = Field(ge=0)
    nodes: list[NodeDetail]


PROFILE_KIND = Literal["mutants", "init_cond", "rates_basic", "rates_advanced"]
LIST_LIMIT = 100


class ProfileSummary(StructuredOutputModel):
    """One loaded profile."""

    name: str
    kind: PROFILE_KIND
    profile_hash: str = Field(description="SHA-256 of the kind and the node-level values; identifies the data.")
    patient_count: int = Field(ge=0)
    node_count: int = Field(ge=0, description="Model nodes that have a column in this profile.")
    source_column_count: int = Field(ge=0, description="Columns in the CSV (genes or nodes).")
    aggregation: Literal["none", "mean", "agreement"] = Field(
        description="How gene columns became node columns: none (columns were nodes), mean, or "
        "agreement (all genes 0, or all 1, else missing)."
    )
    ignored_column_count: int = Field(ge=0)
    zero_coverage_patient_count: int = Field(ge=0)


class CoverageSummary(StructuredOutputModel):
    """Per-patient coverage: non-missing values that will change the model for this kind."""

    minimum: int = Field(ge=0)
    median: float = Field(ge=0)
    maximum: int = Field(ge=0)
    zero_coverage_patients: NameList = Field(
        description="Patients with no usable value; they would be identical to the generic model."
    )


class UnknownColumn(StructuredOutputModel):
    column: str
    suggestions: list[str] = Field(description="Close names (e.g. a case mismatch); may be empty.")


class IgnoredColumn(StructuredOutputModel):
    column: str
    reason: str


class MappingSummary(StructuredOutputModel):
    mapped_nodes: int = Field(ge=0, description="Nodes listed in the mapping file.")
    nodes_not_in_model: NameList
    nodes_without_profile_genes: NameList = Field(
        description="Mapped nodes none of whose genes is a column of the CSV (no node column)."
    )
    nodes_with_missing_genes: NameList = Field(
        description="Nodes aggregated from only some of their genes."
    )


class ProfileLoadResult(ProfileSummary):
    """Result of ``load_profile``: the validation report."""

    server: Literal["PROFILE"]
    session_id: str
    model_revision: str
    columns: NameList = Field(description="Node columns kept, in model order.")
    unknown_column_total: int = Field(ge=0)
    unknown_columns: list[UnknownColumn] = Field(max_length=LIST_LIMIT)
    ignored_columns: list[IgnoredColumn] = Field(max_length=LIST_LIMIT)
    coverage: CoverageSummary
    mapping: MappingSummary | None
    warnings: list[str]


class MutationAssignment(StructuredOutputModel):
    """What became of the mutation records of the model's genes."""

    records: int = Field(ge=0)
    truncating: int = Field(ge=0, description="Set to 0 because the variant truncates the protein.")
    oncokb: int = Field(ge=0, description="Value taken from the OncoKB table.")
    driver: int = Field(ge=0, description="Value inferred from the gene's driver role.")
    unassigned: int = Field(ge=0)
    conflicts: int = Field(ge=0, description="Patient-gene pairs with both 0 and 1; 0 was kept.")


class CopyNumberCalls(StructuredOutputModel):
    """GISTIC calls of the model's genes."""

    amplifications: int = Field(ge=0)
    deep_deletions: int = Field(ge=0)
    used: int = Field(ge=0, description="Calls that gave a value (the mutation had none).")


class MutantProfileResult(ProfileLoadResult):
    """Result of ``build_mutant_profile``: how the values were derived, and the validation report."""

    sources: list[Literal["mutations", "cna"]]
    mutation_patients: int | None = Field(ge=0)
    cna_patients: int | None = Field(ge=0)
    patients_only_in_mutations: NameList = Field(description="Left out: absent from the copy-number file.")
    patients_only_in_cna: NameList = Field(description="Left out: absent from the mutation file.")
    mutations: MutationAssignment | None
    copy_number: CopyNumberCalls | None
    protein_change_column: str | None
    tables_not_supplied: list[Literal["oncokb", "drivers"]]
    csv_file: ArtifactFileSummary


class RnaGeneCategory(StructuredOutputModel):
    """How one gene of the model was classified, from the reference's values."""

    gene: str
    category: Literal["Discarded", "Bimodal", "ZeroInf", "Unimodal"]
    reason: str | None = Field(description="Why a discarded gene was dropped.")
    values: int = Field(ge=0, description="Non-missing values the statistics were computed on.")
    amplitude: float | None = Field(description="Range of the values (max - min).")
    dropout_rate: float | None = Field(description="Fraction of values equal to 0.")
    bimodality_index: float | None
    dip_p_value: float | None
    excess_kurtosis: float | None
    density_peak: float | None


class RnaProfileEntry(ProfileLoadResult):
    """One profile built by ``build_rna_profile``, with its validation report."""

    output: Literal["normalized", "binary"]
    csv_file: ArtifactFileSummary


class RnaProfileResult(StructuredOutputModel):
    """Result of ``build_rna_profile``: gene categories and the profiles built."""

    server: Literal["PROFILE"]
    session_id: str
    model_revision: str
    transform: Literal["none", "log2p1"]
    patient_count: int = Field(ge=0)
    reference_sample_count: int | None = Field(
        ge=0, description="Samples of the reference matrix; null when the cohort is its own reference."
    )
    matrix_gene_count: int = Field(ge=0, description="Genes of the reference matrix with a value.")
    range_threshold: float = Field(description="Median range of those genes / 10.")
    category_counts: dict[str, int] = Field(description="Genes of the model per category.")
    gene_total: int = Field(ge=0)
    genes: list[RnaGeneCategory] = Field(max_length=LIST_LIMIT)
    genes_truncated: bool
    genes_not_in_matrix: NameList
    genes_not_in_reference: NameList
    repeated_genes: NameList = Field(description="Genes on several lines of the matrix: left out.")
    profiles: list[RnaProfileEntry]
    warnings: list[str]


class ProfileListEntry(ProfileSummary):
    patients_outside_intersection: int = Field(
        ge=0,
        description="Patients of this profile missing from at least one other loaded profile.",
    )


class ProfileListResult(StructuredOutputModel):
    """Result of ``list_profiles``."""

    server: Literal["PROFILE"]
    session_id: str
    model_revision: str | None
    count: int = Field(ge=0)
    profiles: list[ProfileListEntry]
    common_patient_count: int | None = Field(
        description="Patients present in every loaded profile; null with fewer than two profiles."
    )


class PatientRecord(StructuredOutputModel):
    patient_id: str
    coverage: int = Field(ge=0, description="Non-missing values that will change the model for this kind.")
    non_missing_values: int = Field(ge=0, description="Non-missing values over all node columns.")
    values: dict[str, float] | None = Field(
        description="Non-missing values in the requested column window; null when patients were paged."
    )


class ProfileInspectionResult(StructuredOutputModel):
    """Result of ``inspect_profile``."""

    server: Literal["PROFILE"]
    session_id: str
    summary: ProfileSummary
    coverage: CoverageSummary
    patient_total: int = Field(ge=0)
    patient_offset: int = Field(ge=0)
    column_total: int = Field(ge=0)
    column_offset: int = Field(ge=0)
    columns_in_window: int = Field(ge=0)
    patients: list[PatientRecord]


PERSONALIZATION_METHOD = Literal["reset_inputs", "init_cond", "rates_basic", "rates_advanced", "mutants"]


class ProfileRef(StructuredOutputModel):
    name: str
    kind: PROFILE_KIND
    profile_hash: str


class ChangeRecord(StructuredOutputModel):
    """One edit of the generic model for one patient."""

    node: str
    parameter: str = Field(description="'$u_<node>' or '$d_<node>' (a rate parameter), or 'istate' (P(node = 1)).")
    before: float | None = Field(description="Value just before this step (earlier methods already applied); null if undeclared.")
    after: float
    method: PERSONALIZATION_METHOD
    note: str | None = None


class SkippedRecord(StructuredOutputModel):
    node: str
    method: PERSONALIZATION_METHOD
    reason: str


class PersonalizationPreview(StructuredOutputModel):
    """Result of ``preview_personalization``: nothing was simulated."""

    server: Literal["PROFILE"]
    session_id: str
    model_revision: str
    patient_id: str
    profiles: list[ProfileRef]
    rate_factor: float | None
    reset_inputs_to: float | None
    change_total: int = Field(ge=0, description="Changes matching the method filter, over all pages.")
    changes_by_method: dict[str, int] = Field(description="All changes per method, ignoring the filter and paging.")
    method_filter: PERSONALIZATION_METHOD | None
    offset: int = Field(ge=0)
    returned: int = Field(ge=0)
    changes: list[ChangeRecord] = Field(max_length=LIST_LIMIT)
    skipped_total: int = Field(ge=0)
    skipped: list[SkippedRecord] = Field(max_length=LIST_LIMIT)
    notes: list[str]


COHORT_STATE = Literal["running", "completed", "cancelled", "failed"]


class CohortCostSummary(StructuredOutputModel):
    """Estimated cost: runs x sample_count x (max_time / time_tick) x nodes."""

    runs: int = Field(
        ge=1,
        description="Simulations to run: a cohort run's patients plus the WT reference; a screen's baselines plus "
        "every treated model.",
    )
    node_count: int = Field(ge=1)
    sample_count: int = Field(ge=1)
    ticks: float = Field(gt=0, description="max_time / time_tick")
    cost_units: float = Field(ge=0)
    threshold_units: float = Field(description="Runs above this need confirm_large_run=true.")
    estimated_cpu_seconds: float = Field(
        ge=0, description="Rough CPU time, from a calibration on the development machine; yours may differ."
    )


class CohortSettingsSummary(StructuredOutputModel):
    sample_count: int
    max_time: float
    time_tick: float
    seed: int
    thread_count: int = Field(description="Engine threads per simulation: 1 inside the pool.")
    workers: int = Field(description="Simulations run in parallel.")


class CohortStartResult(StructuredOutputModel):
    """Result of ``run_cohort``: the run is working in the background."""

    server: Literal["PROFILE"]
    session_id: str
    cohort_run_id: str
    state: COHORT_STATE
    model_revision: str
    profiles: list[ProfileRef]
    rate_factor: float | None
    reset_inputs_to: float | None
    outputs: list[str]
    patient_count: int = Field(ge=1, description="Patients to simulate, not counting the WT reference.")
    excluded_patients: NameList = Field(
        description="Patients in some selected profile but not in all of them (left out)."
    )
    patients_without_values: NameList = Field(
        description="Selected patients with no value that changes the model (same as WT)."
    )
    trajectories_kept: list[str]
    settings: CohortSettingsSummary
    cost: CohortCostSummary
    manifest_file: str
    journal_file: str
    warnings: list[str]


class CohortFailure(StructuredOutputModel):
    patient_id: str
    error: str
    diagnostic: str


class CohortStatusResult(StructuredOutputModel):
    """Result of ``get_cohort_status``, ``cancel_cohort_run`` and ``resume_cohort_run``."""

    server: Literal["PROFILE"]
    session_id: str
    cohort_run_id: str
    state: COHORT_STATE
    wt_status: Literal["pending", "ok", "failed"]
    total: int = Field(ge=0, description="Patients in the run, not counting WT.")
    done: int = Field(ge=0)
    failed: int = Field(ge=0)
    pending: int = Field(ge=0)
    elapsed_seconds: float = Field(ge=0)
    eta_seconds: float | None = Field(description="Estimated time left; null when not running or not yet known.")
    workers: int
    attempts: int = Field(ge=1, description="Starts of the run: 1 plus the number of resumes.")
    failures: list[CohortFailure] = Field(max_length=20, description="First failed patients, in patient order.")
    failed_total: int = Field(ge=0)
    patients_with_skipped_values: int = Field(
        ge=0, description="Finished patients for whom some profile values could not be applied."
    )
    error: str | None
    manifest_file: str
    journal_file: str


# ---------------------------------------------------------------------------
# Results and analysis (spec 05)
# ---------------------------------------------------------------------------

RESULT_STATUS = Literal["ok", "failed", "pending"]
RESULTS_VIEW = Literal["summary", "page", "patient"]


class PatientValue(StructuredOutputModel):
    patient_id: str
    value: float


class OutputStatistics(StructuredOutputModel):
    """One output over the finished patients."""

    output: str
    wt: float | None = Field(description="The WT reference value; null when the WT simulation has not succeeded.")
    n: int = Field(ge=0, description="Finished patients.")
    mean: float | None
    median: float | None
    sd: float | None = Field(description="Sample standard deviation; null with fewer than two patients.")
    minimum: float | None
    maximum: float | None
    highest: list[PatientValue] = Field(max_length=5)
    lowest: list[PatientValue] = Field(max_length=5)


class ResultRow(StructuredOutputModel):
    """One patient: the final probability of each output and its difference from WT."""

    patient_id: str
    status: RESULT_STATUS
    outputs: dict[str, float | None] = Field(
        description="Marginal probability that the output node is ON at the last time point; null unless status is ok."
    )
    delta_vs_wt: dict[str, float | None] = Field(description="Patient minus WT, per output.")
    entropy: float | None = Field(description="TH: the transition entropy at the last time point.")
    error: str | None


class TrajectorySeries(StructuredOutputModel):
    """Output probabilities over time for one patient with a kept trajectory, thinned to at most 100 points."""

    times: list[float] = Field(max_length=100)
    series: dict[str, list[float]]
    points_in_file: int = Field(ge=0)
    wt_series: dict[str, list[float]] | None = Field(description="The same outputs for WT, at the same times.")


class CohortCounts(StructuredOutputModel):
    total: int = Field(ge=0, description="Patients in the run, not counting WT.")
    ok: int = Field(ge=0)
    failed: int = Field(ge=0)
    pending: int = Field(ge=0)


class CohortResultsResult(StructuredOutputModel):
    """Result of ``get_cohort_results``: a summary, a page of rows, or one patient."""

    server: Literal["PROFILE"]
    session_id: str
    cohort_run_id: str
    state: COHORT_STATE
    view: RESULTS_VIEW
    wt_status: RESULT_STATUS
    counts: CohortCounts
    outputs: list[str]
    wt: dict[str, float | None]
    summary: list[OutputStatistics] = Field(max_length=10, description="Filled for the summary view.")
    rows: list[ResultRow] = Field(max_length=100, description="Filled for the page and patient views.")
    offset: int = Field(ge=0)
    limit: int = Field(ge=0)
    total_rows: int = Field(ge=0)
    sort_by: str | None
    descending: bool
    trajectory: TrajectorySeries | None = Field(description="Filled for a patient view when the trajectory was kept.")
    notes: list[str]


class GroupStatistics(StructuredOutputModel):
    group: str
    n: int = Field(ge=0)
    mean: float | None
    median: float | None
    sd: float | None
    minimum: float | None
    maximum: float | None


class GroupTestSummary(StructuredOutputModel):
    name: Literal["mann_whitney_u", "kruskal_wallis"]
    statistic: float | None
    p_value: float | None = Field(description="Two-sided, not adjusted for the number of outputs.")
    note: str | None


class OutputGroupComparison(StructuredOutputModel):
    output: str
    wt: float | None
    groups: list[GroupStatistics] = Field(max_length=20)
    test: GroupTestSummary


class GroupSize(StructuredOutputModel):
    group: str
    n: int = Field(ge=1)


class GroupComparisonResult(StructuredOutputModel):
    """Result of ``compare_groups``."""

    server: Literal["PROFILE"]
    session_id: str
    cohort_run_id: str
    state: COHORT_STATE
    group_column: str
    id_column: str
    clinical_rows: int = Field(ge=0)
    groups: list[GroupSize] = Field(max_length=20)
    test: Literal["mann_whitney_u", "kruskal_wallis"]
    outputs: list[OutputGroupComparison] = Field(max_length=10)
    no_clinical_row: NameList = Field(description="Finished patients missing from the clinical table (left out).")
    no_group_value: NameList = Field(description="Finished patients whose group cell is empty or NA (left out).")
    unfinished_patients: int = Field(ge=0)
    clinical_rows_outside_cohort: int = Field(ge=0)
    warnings: list[str]


class CohortPlotResult(StructuredOutputModel):
    """Result of ``plot_cohort``; the image is also returned inline."""

    server: Literal["PROFILE"]
    session_id: str
    cohort_run_id: str
    kind: Literal["distribution", "heatmap"]
    outputs: list[str]
    patients_plotted: int = Field(ge=0)
    groups: list[GroupSize] = Field(max_length=20, description="Empty when the plot is not grouped.")
    image_file: ArtifactFileSummary


class CohortExportResult(StructuredOutputModel):
    """Result of ``export_cohort_results``."""

    server: Literal["PROFILE"]
    session_id: str
    cohort_run_id: str
    format: Literal["csv", "profile_txt"]
    rows: int = Field(ge=0, description="Data rows in the main file.")
    files: list[ArtifactFileSummary] = Field(max_length=3)
    patients_without_line: int = Field(
        ge=0, description="profile_txt only: failed or pending patients, which the original format cannot hold."
    )
    notes: list[str]


# ---------------------------------------------------------------------------
# Treatment screening (spec 06)
# ---------------------------------------------------------------------------

SCREEN_VIEW = Literal["cohort", "patient"]
EFFECT = Literal["inhibit", "activate"]
DIRECTION = Literal["increase", "decrease"]
SCREEN_PAIR_STATUS = Literal["ok", "failed", "pending", "blocked"]


class PerturbationRecord(StructuredOutputModel):
    node: str
    effect: EFFECT
    strength: float = Field(description="1.0: the node is locked OFF (inhibit) or ON (activate).")


class GoalRecord(StructuredOutputModel):
    output: str
    direction: DIRECTION


class TreatmentRecord(StructuredOutputModel):
    name: str
    perturbations: list[PerturbationRecord]


class ScreenStartResult(StructuredOutputModel):
    """Result of ``screen_treatments``: the screen is working in the background."""

    server: Literal["PROFILE"]
    session_id: str
    screen_id: str
    state: COHORT_STATE
    model_revision: str
    source_cohort_run_id: str | None = Field(description="The cohort run whose personalization and settings were reused.")
    profiles: list[ProfileRef]
    rate_factor: float | None
    reset_inputs_to: float | None
    objective: list[GoalRecord]
    patient_count: int = Field(ge=1)
    treatment_count: int = Field(ge=1)
    treatments: list[TreatmentRecord] = Field(max_length=100, description="The first 100 treatments, in screen order.")
    excluded_patients: NameList = Field(
        description="Patients in some selected profile but not in all of them (left out)."
    )
    patients_without_values: NameList = Field(
        description="Selected patients with no value that changes the model (their model is the generic one)."
    )
    settings: CohortSettingsSummary
    cost: CohortCostSummary
    manifest_file: str
    journal_file: str
    warnings: list[str]


class ScreenFailure(StructuredOutputModel):
    patient_id: str
    treatment: str | None = Field(description="Null for the untreated baseline.")
    error: str
    diagnostic: str


class BaselineCounts(StructuredOutputModel):
    done: int = Field(ge=0)
    failed: int = Field(ge=0)
    pending: int = Field(ge=0)


class TreatedCounts(StructuredOutputModel):
    total: int = Field(ge=0, description="Patients x treatments.")
    done: int = Field(ge=0)
    failed: int = Field(ge=0)
    pending: int = Field(ge=0)
    blocked: int = Field(
        ge=0, description="Not simulated because the patient's baseline failed (see resume_screen)."
    )


class ScreenStatusResult(StructuredOutputModel):
    """Result of ``get_screen_status``, ``cancel_screen`` and ``resume_screen``."""

    server: Literal["PROFILE"]
    session_id: str
    screen_id: str
    state: COHORT_STATE
    patients: int = Field(ge=0)
    treatments: int = Field(ge=0)
    baselines: BaselineCounts = Field(description="Untreated simulations, one per patient, done first.")
    treated: TreatedCounts
    elapsed_seconds: float = Field(ge=0)
    eta_seconds: float | None = Field(description="Estimated time left; null when not running or not yet known.")
    workers: int
    attempts: int = Field(ge=1, description="Starts of the screen: 1 plus the number of resumes.")
    failures: list[ScreenFailure] = Field(max_length=20, description="First failed simulations, in patient order.")
    failed_total: int = Field(ge=0)
    error: str | None
    manifest_file: str
    journal_file: str


class TreatmentRanking(StructuredOutputModel):
    """One treatment over the patients where its simulation and their baseline both succeeded."""

    rank: int | None = Field(description="1 is best by mean score; null when no patient has a result yet.")
    treatment: str
    perturbations: list[PerturbationRecord]
    n: int = Field(ge=0, description="Patients with a result.")
    failed: int = Field(ge=0)
    pending: int = Field(ge=0)
    blocked: int = Field(ge=0)
    mean_score: float | None
    median_score: float | None
    fraction_improved: float | None = Field(description="Share of the n patients whose score is above min_effect.")
    mean_delta: dict[str, float | None] = Field(description="Mean over patients of treated minus untreated, per output.")
    mean_outputs: dict[str, float | None] = Field(description="Mean final probability under the treatment, per output.")


class PatientTreatmentRow(StructuredOutputModel):
    """One treatment for one patient."""

    rank: int | None = Field(description="1 is best for this patient; null unless status is ok.")
    treatment: str
    perturbations: list[PerturbationRecord]
    status: SCREEN_PAIR_STATUS
    outputs: dict[str, float | None] = Field(
        description="Marginal probability that the output is ON at the last time point under the treatment."
    )
    delta: dict[str, float | None] = Field(description="Treated minus the patient's untreated model, per output.")
    score: float | None = Field(description="Mean over the objective of the delta signed by its direction.")
    error: str | None


class ScreenResultsResult(StructuredOutputModel):
    """Result of ``get_screen_results``: treatments ranked across the cohort, or for one patient."""

    server: Literal["PROFILE"]
    session_id: str
    screen_id: str
    state: COHORT_STATE
    view: SCREEN_VIEW
    objective: list[GoalRecord]
    outputs: list[str]
    patients: int = Field(ge=0)
    treatments: int = Field(ge=0)
    baselines: BaselineCounts
    treated: TreatedCounts
    baseline_mean: dict[str, float | None] = Field(description="Mean untreated probability over the patients with a baseline.")
    ranking: list[TreatmentRanking] = Field(max_length=100, description="Filled for the cohort view.")
    patient_id: str | None = Field(description="Set for the patient view.")
    patient_baseline_status: Literal["ok", "failed", "pending"] | None
    patient_baseline: dict[str, float | None] | None = Field(description="The patient's untreated outputs.")
    pairs: list[PatientTreatmentRow] = Field(max_length=100, description="Filled for the patient view.")
    offset: int = Field(ge=0)
    limit: int = Field(ge=0)
    total_rows: int = Field(ge=0)
    min_effect: float
    noise_floor: float = Field(
        description="About two standard errors of the difference of two probabilities estimated from "
        "sample_count samples each (worst case): a conservative bound on sampling noise for one output."
    )
    notes: list[str]
