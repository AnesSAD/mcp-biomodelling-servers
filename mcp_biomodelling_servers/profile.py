"""Entry point for the PROFILE MCP server.

When installed via pip/uvx, run as:
    uvx --from mcp-biomodelling-servers mcp-profile-server
"""
from __future__ import annotations

import sys
from collections.abc import Sequence

from mcp_biomodelling_servers.cli import print_info


def main(argv: Sequence[str] | None = None) -> None:
    arguments = list(sys.argv[1:] if argv is None else argv)
    if arguments[:1] == ["accept"]:  # the user's command to accept rules, not an agent tool
        from mcp_biomodelling_servers.PROFILE.cli import accept_main  # noqa: PLC0415

        raise SystemExit(accept_main(arguments[1:]))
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
