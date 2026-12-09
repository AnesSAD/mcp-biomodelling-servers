"""Strict structured outputs of the PROFILE tools."""
from __future__ import annotations

from typing import Literal

from pydantic import Field

from mcp_biomodelling_servers.structured_outputs import (
    ActiveSessionSummary,
    ArtifactCleanupResult,
    ArtifactFileListResult,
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
