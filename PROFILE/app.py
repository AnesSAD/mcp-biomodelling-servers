"""Shared MCP application instance for PROFILE registration modules."""

from mcp.server.mcpserver import MCPServer

from mcp_biomodelling_servers import __version__
from mcp_biomodelling_servers.handoff import enable_local_handoff_blobs
from mcp_biomodelling_servers.tool_registration import domain_tool

from .guidance import PROFILE_SERVER_INSTRUCTIONS

mcp = MCPServer(
    "PROFILE",
    title="PROFILE Patient-Specific Model Personalization",
    description=(
        "Personalize a generic MaBoSS Boolean model with per-patient omics "
        "profiles, simulate cohorts, and screen treatments."
    ),
    instructions=PROFILE_SERVER_INSTRUCTIONS,
    version=__version__,
)


# Sandboxed hosts give each server a private filesystem: resolve handoff
# artifacts it cannot see from verified handoff_bundle copies.
enable_local_handoff_blobs()


def tool(**metadata):
    """Register tools with actionable expected domain errors."""
    return domain_tool(mcp, **metadata)
