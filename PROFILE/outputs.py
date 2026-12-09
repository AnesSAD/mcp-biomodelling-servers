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
