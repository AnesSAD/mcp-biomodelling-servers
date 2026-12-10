# 09 — Packaging and integration

Status: Accepted (2026-12-09)

## Purpose

Defines where the code lives, how the server is installed and started, and
which shared files of the repository change.

## Background

Each existing server has:

- a folder at the repository root (`MaBoSS/`, `NeKo/`, `PhysiCell/`,
  `BioMASS/`) with `server.py`, `session_manager.py`, `services/`, `tools/`,
  `server.json` (MCP registry entry), and `README.md`;
- an entry module `mcp_biomodelling_servers/<name>.py` and a console script
  in `pyproject.toml` `[project.scripts]` (e.g.
  `mcp-maboss-server = "mcp_biomodelling_servers.maboss:main"`);
- a plugin `plugins/<name>/` with `plugin.json` and `mcp.json`, plus
  `.claude-plugin/` copies. They pin
  `uvx --from mcp-biomodelling-servers==<version>`;
- a section in the root `README.md` (install table, `mcp.json` examples);
- version-sync checks: the release process updates the versions in
  `server.json` and in the plugin files, and
  `tests/test_package_metadata.py` checks them;
- shared code in `mcp_biomodelling_servers/` (artifacts, handoffs, structured
  outputs, tool registration, inline sources, timestamps).

## Proposal

### Layout

```
PROFILE/
  specs/                  ← these documents
  README.md               ← server documentation
  server.json             ← MCP registry entry
  __init__.py
  app.py                  ← MCPServer instance and instructions
  server.py               ← tool definitions (thin)
  session_manager.py
  contracts.py            ← Pydantic structured outputs
  guidance.py             ← agent manual, prompts
  services/
    model.py              ← load, classify nodes, regulatory graph (spec 01)
    profiles.py           ← CSV parsing, mapping, validation (spec 02)
    personalize.py        ← the four methods (spec 03)
    cohort.py             ← pool, background runs, resume (spec 04)
    results.py            ← tables, summaries, comparisons, plots (spec 05)
    treatments.py         ← screens (spec 06)
    handoff.py            ← import/export (spec 08)
  tools/
    resources.py, guidance.py
mcp_biomodelling_servers/profile.py   ← entry point (main)
plugins/profile/                      ← plugin.json, mcp.json, .claude-plugin/
```

`server.py` stays thin, and the logic lives in `services/`, so that the
methods can be unit-tested without MCP. This avoids repeating the 2,000-line
`MaBoSS/server.py`.

### Shared changes

- `pyproject.toml`: add `mcp-profile-server = "mcp_biomodelling_servers.profile:main"`,
  and add `PROFILE` to the packaged modules.
- `README.md`: add PROFILE to the server list, the plugin table, and the
  `mcp.json` examples.
- `CHANGELOG.md`: add an entry.
- `.claude-plugin/marketplace.json` (root): add the `profile` plugin.
- `handoff.py`, `handoff_bundle.py`, `MaBoSS/server.py`: see spec 08.
- Shared helpers moved to `mcp_biomodelling_servers/` if decision 4 of
  spec 01 is accepted.

### Dependencies

No new runtime dependency is expected. pandas, numpy, pyMaBoSS (`maboss`),
`cmaboss`, and matplotlib are already used. If group statistics are accepted
(spec 05), `scipy` is needed: check whether it is already a transitive
dependency. No R, Perl, or bundled MaBoSS binaries.

### Licensing

The original PROFILE is BSD-3-Clause; this repository is GPL-3.0-only. Code
that ports the original logic keeps a header comment crediting the original
authors and the BSD notice, as BSD-3 requires. Any test data copied from the
original repository keeps its notice (spec 10).

## Implementation notes

Where the repository differs from the proposal above (agreed 2026-12-10):

- **Modules.** There is no `services/handoff.py`: patient export is in
  `services/export.py`, background runs in `services/runs.py`, screens in
  `services/treatments.py` and `services/screen_results.py`. Tools are split
  into `server.py` and `tools/{cohort,results,screens,handoffs,resources,guidance}.py`.
- **Two marketplaces.** `profile` is listed in `.claude-plugin/marketplace.json`
  and in `.agents/plugins/marketplace.json`.
- **Release files.** `scripts/check_release.py`, `.github/workflows/release.yml`
  and `tests/test_package_metadata.py` cover the fifth manifest.
- **Version.** The files stay at the current package version until the release
  that bumps everything to 2.6.0. The `profile` plugin and registry entry only
  work once that release is on PyPI.
- **Licence.** The original BSD-3 text is `PROFILE/LICENSE-PROFILE`, shipped in
  the wheel; the modules porting original logic refer to it.

## Decisions

1. **Publication.** **Decided (2026-12-09):** `plugins/profile` and `server.json` ship
   in the same release as the server.
2. **Version.** **Decided (2026-12-09):** PROFILE follows the package version; the
   first release with it is 2.6.0.
3. **Agent manual.** **Decided (2026-12-09):** in `PROFILE/guidance.py`, as in MaBoSS.

## Out of scope

CI workflow details. They follow the existing `.github/workflows` once the
test plan (spec 10) is accepted.
