"""Public input contracts and safety annotations for PROFILE MCP tools."""

from typing import Annotated, Literal

from mcp.types import ToolAnnotations
from pydantic import BaseModel, ConfigDict, Field

from .services.treatments import MAX_PERTURBATIONS

NonEmptyString = Annotated[
    str,
    Field(
        min_length=1,
        pattern=r".*\S.*",
        description="A non-empty string containing at least one non-whitespace character.",
    ),
]

ProfileName = Annotated[
    str,
    Field(
        pattern=r"^[A-Za-z0-9][A-Za-z0-9_.-]{0,63}$",
        description=(
            "Profile name: 1-64 letters, digits, '_', '.' or '-', starting with a letter or digit."
        ),
    ),
]

HandoffArtifactPrefix = Annotated[
    str,
    Field(
        min_length=1,
        max_length=128,
        pattern=r"^[A-Za-z0-9](?:[A-Za-z0-9._-]{0,126}[A-Za-z0-9_-])?$",
        description="Safe basename prefix for exported files. Directory components and a trailing dot are forbidden.",
    ),
]

READ_ONLY = ToolAnnotations(
    read_only_hint=True, destructive_hint=False, idempotent_hint=True, open_world_hint=False
)
IDEMPOTENT = ToolAnnotations(
    read_only_hint=False, destructive_hint=False, idempotent_hint=True, open_world_hint=False
)
NON_IDEMPOTENT = ToolAnnotations(
    read_only_hint=False, destructive_hint=False, idempotent_hint=False, open_world_hint=False
)
DESTRUCTIVE = ToolAnnotations(
    read_only_hint=False, destructive_hint=True, idempotent_hint=False, open_world_hint=False
)
IDEMPOTENT_DESTRUCTIVE = ToolAnnotations(
    read_only_hint=False, destructive_hint=True, idempotent_hint=True, open_world_hint=False
)


class PerturbationInput(BaseModel):
    """One node locked by a treatment."""

    model_config = ConfigDict(extra="forbid")

    node: NonEmptyString = Field(description="Model node to perturb (see inspect_model).")
    effect: Literal["inhibit", "activate"] = Field(description="'inhibit' locks the node OFF, 'activate' locks it ON.")
    strength: float = Field(
        default=1.0,
        description="Must be 1.0: only full inhibition or activation is supported in this version.",
    )


class TreatmentInput(BaseModel):
    """A named set of node perturbations, applied after the patient's personalization."""

    model_config = ConfigDict(extra="forbid")

    name: NonEmptyString | None = Field(
        default=None,
        max_length=100,
        description="Unique name. Default: the perturbations, e.g. 'inhibit PI3K + inhibit AKT'.",
    )
    perturbations: list[PerturbationInput] = Field(min_length=1, max_length=MAX_PERTURBATIONS)


class GoalInput(BaseModel):
    """What a treatment should do to one output."""

    model_config = ConfigDict(extra="forbid")

    output: NonEmptyString = Field(description="Output node, e.g. 'Apoptosis'.")
    direction: Literal["increase", "decrease"] = Field(
        description="Whether a good treatment raises or lowers the probability that this output is ON."
    )
