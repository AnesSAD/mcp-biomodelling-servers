# 10 — Validation and tests

Status: Accepted (2026-12-09)

## Purpose

Defines how we show that the server reproduces the original PROFILE, and
which automated tests it ships with.

## Background

- The original repository provides models (Fumia2013 with 98 nodes, Zanudo
  with 73, Cohen with 32), profile CSVs (`Results/Profiles/`, including
  `short.csv` with 4 patients), and example results
  (`Results/Simulations/*.txt`). `example1_Mac.sh` runs Fumia2013 with
  `Fumia_META_mutCNA.csv` as mutants.
- MaBoSS is stochastic. Results depend on `sample_count` and the seed, and may
  differ slightly between engine versions: the original bundles old MaBoSS
  binaries, and this suite uses `cmaboss`.
- The existing test suite (`tests/`) covers, for each server: session
  managers, MCP error messages (`test_*_mcp_errors.py`), structured output
  schemas (`test_cross_server_output_schemas.py`), handoff contracts, server
  startup, and package metadata.
- Montagud2021 (prostate, `models/` in this repo) is the model that Montagud
  et al. 2022 personalized. It is a realistic use case, but the original
  repository holds no profiles for it.

## Proposal

### 1. Parity with the original (one-time study, plus a reduced test in CI)

- **Reference data.** Run the original `MaBoSS_specific.py` once, outside CI,
  with a fixed seed. Cases: Fumia2013 × a subset of ~20 patients for each
  method (`mutants` from `Fumia_META_mutCNA.csv`, `init_cond` and
  `rates_basic` from `Fumia_META_RNA_norm.csv`, `rates_advanced` from the same
  file with Fumia's `.reggraph`). Store the outputs as reference files.
- **Exact check of the personalized model.** For each patient, the
  personalized `.cfg` values (rates and istates) produced by the server must
  equal those of the original's edited `.cfg` files, up to the 5-decimal
  rounding. This is deterministic and runs in CI.
- **Statistical check of the simulation.** Each output probability must agree
  within a tolerance derived from `sample_count`, e.g. 4 standard errors
  √(p(1−p)/n). The tolerance accounts for engine differences. This runs in
  CI on a few patients with a small `sample_count`; the full study is
  documented.
- **Report.** `docs/profile-parity.md` records the parity study, in the
  style of the existing `docs/` reports.

### 2. Unit tests (no MCP)

- Model: node classification and regulatory graph derived from logic, on
  handcrafted BND snippets (input, constant, dual regulator, node without
  `$u_`/`$d_`).
- Profiles: parsing (empty first header, NA tokens), domain checks, gene →
  node aggregation rules, intersection/union of patients.
- Personalization: each method, with expected parameter values; combination
  order; rounding.
- Cohort: resume after a simulated failure; deterministic result order; the
  manifest contents.
- Treatments: full inhibition equals a mutant; score and ranking computation.

### 3. MCP-level tests

Following existing patterns:
- `test_profile_mcp_errors.py`: actionable errors (unknown node, bad kind,
  out-of-range values, no outputs, run too large without confirmation).
- `test_profile_session_manager.py`.
- Additions to `test_cross_server_output_schemas.py`,
  `test_server_startup.py`, `test_package_metadata.py`, and the handoff tests
  (spec 08).

### 4. Fixtures

- Cohen (32 nodes) and a 3–4-node toy model for fast tests.
- `short.csv` (4 patients), plus small handcrafted CSVs.
- Files copied from the original repository keep their BSD-3 notice in
  `tests/data/profile/LICENSE-PROFILE`.

## Notes for the development plan

- **Running the original (agreed 2026-12-10).** The reference outputs come from
  the unmodified original script and its Linux MaBoSS binary in an isolated
  amd64 Docker container: the original ships only x86_64 binaries.

## Implementation notes (2026-12-10)

- **Parity.** `tests/test_profile_parity.py` with fixtures in
  `tests/data/profile/`; reference generation and the one-time study in
  `scripts/profile_parity/`; report in `docs/profile-parity.md`. Result: exact
  parameters and initial states in all 7 cases (including WT, `mutants` +
  `rates_basic` and all four methods), no simulated value beyond tolerance.
- **Tolerance** (refines proposal 1 and decision 2):
  `4 * sqrt(p(1-p) * (1/n_ours + 1/n_ref)) + 0.005`, with `p` the mean of the two
  values. Both sides are sampled, and `4 * sqrt(p(1-p)/n)` alone allows no
  difference at all when `p` is 0 or 1; 0.005 covers the original's 3-decimal
  printing.
- **Published results.** The repository's example result files date from 2018 and
  differ from what the script at the reference commit gives, mostly because of a
  typo in the 2018 script's activating-mutant line. Part of the gap is
  unexplained. They are not used as reference data.
- **Where the tests of proposals 2 and 3 are.** `tests/test_profile_*.py`, one
  file per feature (model, regulation, profiles, personalization, cohort,
  results, treatments, screens, handoffs, MCP surface), not the file names
  listed above. They use handcrafted models and CSVs.
- **Fixtures of proposal 4 not added:** Cohen and `short.csv`.
- **Montagud2021** (decision 4) is still to do: no profiles for it.

## Decisions

1. **Parity reference.** **Decided (2026-12-09):** run the original script once,
   store its outputs in `tests/data/profile/`, and document the exact command.
2. **Simulation tolerance in CI.** **Decided (2026-12-09):** 4 standard errors, a
   small `sample_count` (≈500), and at most 5 patients.
3. **Original data in the repository.** **Decided (2026-12-09):** small subsets only
   (a few patients, one model), with the BSD-3 notice.
4. **Montagud2021.** **Decided (2026-12-09):** a documented example once profiles for
   it are available; not a V1 test.

## Out of scope

Validating the biology of the models themselves.
