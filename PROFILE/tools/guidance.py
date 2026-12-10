"""Prompt and static documentation resource registrations for PROFILE."""

from ..app import mcp
from ..guidance import PROFILE_AGENT_MANUAL, PROFILE_PERSONALIZATION_METHODS


@mcp.prompt(
    name="profile_workflow_prompt",
    title="PROFILE personalization workflow",
    description="System prompt and operating manual for the PROFILE agent.",
)
def profile_workflow_prompt() -> str:
    """Return the PROFILE workflow and operating rules."""
    return PROFILE_AGENT_MANUAL


@mcp.resource(
    uri="docs://profile/personalization_methods",
    name="PROFILE Personalization Methods",
    title="PROFILE personalization methods",
    description="Profile kinds and exactly how each one changes a patient's model.",
    mime_type="text/markdown",
)
def profile_personalization_methods_resource() -> str:
    """Return the profile kinds and personalization rules."""
    return PROFILE_PERSONALIZATION_METHODS


@mcp.resource(
    uri="docs://profile/agent_manual",
    name="PROFILE Agent Operations Manual",
    title="PROFILE agent operations manual",
    description="Workflow, derived model information, tools and rules for PROFILE.",
    mime_type="text/markdown",
)
def profile_agent_manual_resource() -> str:
    """Return the PROFILE agent operations manual."""
    return PROFILE_AGENT_MANUAL
