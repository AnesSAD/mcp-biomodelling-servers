# 07 — MCP tools

Status: Accepted (2026-12-09)

## Purpose

Defines the tools, resources and prompts the PROFILE server exposes, with
their main parameters and outputs. Names and parameters are final only once
specs 01–06 are accepted.

## Conventions (taken from the existing servers)

- Tools are registered through `mcp_biomodelling_servers/tool_registration.py::domain_tool`.
  Expected failures (`ValueError`, `RuntimeError`, `OSError`, `KeyError`)
  become actionable `ToolError` messages; anything else is masked and logged.
- Each tool returns a short text and a typed structured output, a Pydantic
  model based on `mcp_biomodelling_servers/structured_outputs.py`.
- Every stateful tool takes an optional `session_id`. When it is omitted, the
  active default session is used.
- Tables returned to the agent are bounded (≤100 rows and ≤100 columns per
  call). Full data stay in artifacts.
- Each tool says in its description what to call next ("NEXT STEP: …"), as
  the MaBoSS server does.
- Tool annotations (read-only, idempotent, destructive) follow the existing
  servers.

## Tools

### Sessions (same pattern as the other servers)

| Tool | Purpose |
|---|---|
| `create_session(label?)` | New session; becomes the default. |
| `list_sessions()` | Active sessions. |
| `list_artifact_sessions()` | Sessions found on disk, including after a restart. |
| `set_default_session(session_id)` | Change the default session. |
| `delete_session(session_id)` | Close a session; artifacts stay on disk. |

### Model (spec 01)

| Tool | Purpose |
|---|---|
| `load_model(bnd_path?, cfg_path?, bnd_text?, cfg_text?)` | Load the generic model. Returns the node classes, the derived regulatory graph summary, nodes without rate parameters, settings, and the model revision. |
| `import_maboss_handoff(manifest_path? / bundle?)` | Load from a MaBoSS handoff (spec 08). |
| `inspect_model(nodes?)` | Node classes, regulators, and rate parameters for selected nodes (≤25). |

### Profiles (spec 02)

| Tool | Purpose |
|---|---|
| `load_profile(name, kind, csv_path? / csv_text?, mapping_path?)` | Load one profile table and return the validation report. |
| `inspect_profile(name, patients?)` | Coverage summary, or values for selected patients. |
| `list_profiles()` | Profiles in the session with their kinds and hashes. |
| `build_mutant_profile(name, mutations_path?, cna_path?, mapping_path?, oncokb_path?, drivers_path?, symbols_path?, sample_id_length?)` | Build a `mutants` profile from omics files and load it (spec 11, added 2026-12-10). |

### Personalization (spec 03)

| Tool | Purpose |
|---|---|
| `preview_personalization(patient_id, profiles, rate_factor?, reset_inputs_to?)` | List every change (node, parameter, before, after, method) for one patient. Runs no simulation. |

### Cohort (specs 04, 05)

| Tool | Purpose |
|---|---|
| `run_cohort(profiles, outputs, rate_factor?, patients?, settings?, confirm_large_run?)` | Start a background cohort run (WT + patients). Returns a `cohort_run_id` and a cost estimate. |
| `get_cohort_status(cohort_run_id)` | Progress, failures, and time estimate. |
| `cancel_cohort_run(cohort_run_id)` | Stop a run; finished patients are kept. |
| `resume_cohort_run(cohort_run_id)` | Simulate only the missing patients. |
| `get_cohort_results(cohort_run_id, view=summary\|page\|patient, …)` | Bounded results (spec 05). |
| `compare_groups(cohort_run_id, clinical_csv, group_column)` | Group summaries and tests (spec 05, if accepted). |
| `plot_cohort(cohort_run_id, kind, group_column?)` | PNG plots (spec 05, if accepted). |

### Treatments (spec 06)

| Tool | Purpose |
|---|---|
| `screen_treatments(objective, profiles \| cohort_run_id, treatments \| candidate_nodes + mode + effect, …, confirm_large_run?)` | Start a background screen (targets: see spec 06). Returns a `screen_id`. |
| `get_screen_status(screen_id?)` / `cancel_screen(screen_id?)` / `resume_screen(screen_id?)` | Progress, stop, and simulate only what is missing (decision 2). |
| `get_screen_results(screen_id?, view=cohort\|patient, patient_id?, min_effect?, offset?, limit?)` | Bounded ranked results. |

### Export (spec 08)

| Tool | Purpose |
|---|---|
| `export_patient_model(patient_id, profiles, treatment?, format=bnd_cfg\|maboss_handoff\|physicell_handoff, rate_factor?, reset_inputs_to?, outputs?, target_cell_type?, biological_context?, pseudonymize?, artifact_prefix?)` | Write one personalized (and optionally treated) model. |
| `export_handoff_bundle(manifest_path)` | Pack a patient-model handoff for a server that cannot read PROFILE's files. |
| `export_cohort_results(cohort_run_id, format=csv\|profile_txt)` | Write result files (spec 05). |

### Files

| Tool | Purpose |
|---|---|
| `list_generated_files(session_id?)` / `clean_generated_files(session_id)` | Same as the other servers. |

Count: 29 tools, comparable to the MaBoSS and PhysiCell servers.

## Resources and prompts

- `docs://profile/agent_manual`: the full workflow, with methods and caveats.
- `docs://profile/personalization_methods`: spec 03 in agent-ready form.
- `profile://session/{id}/model`, `…/profiles`, `…/runs`: read-only session
  state.
- Prompt `profile_workflow_prompt`: a guided workflow, from loading a model to
  ranking treatments.
- Server instructions (shown to the agent at connection time): one paragraph,
  in the style of the other servers. "Create one session per generic model;
  validate profiles before running; outputs are required; personalized results
  are model predictions…"

## Decisions

1. **Profile loading.** **Decided (2026-12-09):** one `load_profile` call per file,
   with a name and a kind.
2. **Background runs.** **Decided (2026-12-09):** start / status / cancel / resume /
   results tools, for both cohort runs and treatment screens.
3. **Group comparison and plots.** **Decided (2026-12-09):** `compare_groups` and
   `plot_cohort` are included (spec 05 decisions 2 and 3).
4. **Tool names.** **Decided (2026-12-09):** no prefix (`load_model`, `run_cohort`).

## Out of scope

Exact Pydantic field definitions; they are written during development.
