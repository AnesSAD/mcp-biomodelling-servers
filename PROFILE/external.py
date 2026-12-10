"""Load the pyMaBoSS module prepared by the MaBoSS server package.

PROFILE reuses the MaBoSS server's collision-safe import and its bundled
``cmaboss`` engine installation rather than repeating them. The MaBoSS package
is a top-level module in a source checkout and lives under
``mcp_biomodelling_servers`` once installed.
"""
try:  # source checkout
    from MaBoSS.external import pymaboss
except ImportError:  # installed package
    from mcp_biomodelling_servers.MaBoSS.external import pymaboss  # type: ignore[no-redef]

__all__ = ["pymaboss"]
