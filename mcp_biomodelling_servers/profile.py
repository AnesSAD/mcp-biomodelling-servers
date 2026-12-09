"""Entry point for the PROFILE MCP server.

When installed via pip/uvx, run as:
    uvx --from mcp-biomodelling-servers mcp-profile-server
"""
from __future__ import annotations

from collections.abc import Sequence

from mcp_biomodelling_servers.cli import print_info


def main(argv: Sequence[str] | None = None) -> None:
    if print_info(
        "mcp-profile-server",
        "Personalize generic Boolean models with per-patient omics profiles and simulate cohorts.",
        argv,
    ):
        return
    from mcp_biomodelling_servers.PROFILE.server import mcp  # noqa: PLC0415

    mcp.run()


if __name__ == "__main__":
    main()
