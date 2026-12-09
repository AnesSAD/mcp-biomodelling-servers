"""Model-facing operating guidance for the PROFILE MCP server."""

PROFILE_SERVER_INSTRUCTIONS = (
    "Create one session per generic Boolean model and pass `session_id` explicitly "
    "when several are active. Load the generic MaBoSS model with `load_model`, "
    "then read what PROFILE derived from it (node kinds, regulators, nodes that "
    "cannot receive rate changes) with `inspect_model`. Load each patient profile "
    "CSV with `load_profile` (a name and a kind) and read its validation report "
    "(dropped columns, columns without effect, patient coverage) before using it, "
    "and check a patient's personalization with `preview_personalization` (it lists "
    "every change; nothing is simulated). Simulate the cohort with `run_cohort` (output nodes are "
    "required; it runs in the background, follow it with `get_cohort_status`), then read "
    "it with `get_cohort_results`, compare clinical groups with `compare_groups`, draw it "
    "with `plot_cohort` and write it out with `export_cohort_results`. Personalized "
    "results are model predictions, not clinical advice. Read "
    "`docs://profile/agent_manual` or use `profile_workflow_prompt` for the "
    "complete workflow."
)

PROFILE_AGENT_MANUAL = """
# PROFILE Agent Operations Manual

PROFILE personalizes a *generic* Boolean model (one shared by all patients, built
from the literature) with per-patient omics profiles, simulates the patients with
MaBoSS, and compares them. It is a port of the simulation half of
sysbio-curie/PROFILE (Béal et al. 2018).

> **Implementation status.** Model loading and inspection, profile loading, the
> personalization preview, cohort runs and their results (tables, group
> comparison, plots, exports) are available. Treatment screening and handoffs
> are added in later releases of this server.

## 1. Recommended workflow (available now)
1. **Session:** `create_session()`: one session per generic model.
2. **Load the model:** `load_model(bnd_path=..., cfg_path=...)`, or pass the file
   content as `bnd_text` / `cfg_text` when this server cannot read your files.
   A session holds exactly one model; use a new session for another model.
3. **Read the report:** node counts by kind, the suggested output nodes, nodes
   without `$u_X`/`$d_X` rate parameters, nodes with dual regulators, and the
   simulation settings.
4. **Inspect nodes:** `inspect_model(nodes=[...])`, or page through all nodes
   with `offset`/`limit` and an optional `kind` filter.
5. **Load profiles:** `load_profile(name, kind, csv_path=... | csv_text=...)`, one
   call per file; read the validation report (section 3).
6. **Review them:** `list_profiles()` for kinds, hashes and patient overlap;
   `inspect_profile(name)` for per-patient coverage, or
   `inspect_profile(name, patients=[...])` for values.
7. **Preview a patient:** `preview_personalization(patient_id, profiles=[...],
   rate_factor=...)` lists every change (node, parameter, before, after, method)
   without simulating. Check a few patients before any cohort run.
8. **Run the cohort:** `run_cohort(profiles=[...], outputs=[...], rate_factor=...)`
   returns a `cohort_run_id` at once; poll `get_cohort_status()`. See section 5.
9. **Read the results:** `get_cohort_results()`, `compare_groups(...)`, `plot_cohort(...)`,
   `export_cohort_results()`. See section 6.

## 2. What PROFILE derives from the model
* **Node kind.** `input`: rule is the node itself (an external signal).
  `constant`: rule is `0` or `1`. `regulated`: anything else. `declared_output`
  says whether the `.cfg` marks the node as an output (`is_internal = 0`).
* **Regulators.** From each node's logic, by its truth table: an *activator*
  never switches the node OFF when turned ON, an *inhibitor* never switches it
  ON, a *dual* regulator does both (non-monotone logic such as XOR). Variables
  that do not change the result are not regulators. A node's own occurrence in
  its rule is ignored. For rules with more than 20 variables the signs of the
  occurrences are used instead (`regulation_method = "syntactic"`).
* **`.reggraph` override.** Pass `reggraph_text` / `reggraph_path` to replace the
  derived graph with the original PROFILE format, one `target -> player`
  (activator) or `target -| player` (inhibitor) per line.
* **Suggested outputs.** Regulated nodes that no other node depends on. Choosing
  outputs is mandatory before any simulation: without it MaBoSS enumerates all
  2^N states.
* **Rate parameters.** Rate-based personalization and mutants need `$u_X` and
  `$d_X` parameters. Nodes without them are reported and can only receive
  initial conditions.

## 3. Patient profiles
A profile is a table with one row per patient (first column: patient ID, any
header) and one column per model node, as CSV. Missing values are `NA`, `NaN` or
empty. The **kind** is chosen by you at load time (it is not inferred from the file
name) and fixes the allowed values:

| Kind | Values | Meaning |
|---|---|---|
| `mutants` | 0, 1, NA | node locked OFF (0) or ON (1) |
| `init_cond` | 0-1, NA | initial probability of the node being ON |
| `rates_basic` | 0-1, NA | scales the node's own up/down rates |
| `rates_advanced` | 0-1, NA | scales the rates of the nodes it regulates |

Rules:
* Out-of-range or non-numeric values are an **error**; nothing is clipped.
  Duplicate patient IDs or columns, ragged rows and files over 5,000 patients or
  500 columns are errors too.
* Columns that are not model nodes are **dropped** and listed in
  `unknown_columns` with close-name suggestions (typically a case mismatch; node
  names are case-sensitive). If no column matches, the load fails.
* `ignored_columns` lists node columns with no effect for the chosen kind: nodes
  without `$u_X`/`$d_X` for `rates_basic` and `mutants`; for `rates_advanced`,
  nodes that regulate no node having rate parameters (input nodes always count).
* **Coverage** is the number of non-missing values per patient that will change
  the model. Patients with zero coverage would be identical to the generic model
  and are flagged.
* **Gene-level profiles:** pass `mapping_path` / `mapping_text` in the original
  PROFILE `namesToHugo` format (tab-separated, header `Node<TAB>HGNC.symbols`, one
  line per node with comma-separated genes). The CSV columns are then gene
  symbols (case-sensitive). A node's value is the **mean** of its genes present in
  the CSV, skipping missing values; for `mutants` it is kept only if all those
  genes agree (all 0 or all 1), otherwise it is NA. The report lists mapped nodes
  that are not in the model, nodes with no gene in the CSV, and nodes aggregated
  from only some of their genes.
* Profile names are unique within a session and profiles are immutable: to fix a
  file, load it again under a new name. `profile_hash` identifies the data.
* A session may hold several profiles. A cohort run only simulates patients that
  are in **every** profile it combines; `list_profiles` shows how many patients
  each profile would lose.

## 4. Personalization
Each patient's model is the generic model plus the changes below, applied in this
fixed order; every step reads the value the previous steps left (`before` in the
preview). Values are rounded to 5 decimals; missing values (NA) are skipped.

| Step | Effect on node `X` with value `v` |
|---|---|
| `reset_inputs` (optional) | input nodes start at `reset_inputs_to`; constant nodes at their value |
| `init_cond` | initial probability of `X` being ON = `v` |
| `rates_basic` | `$u_X *= f^(2v-1)`, `$d_X *= 1/f^(2v-1)` (rounded), and initial state = `v` |
| `rates_advanced` | `$u_T *= f^(2m-1)` with `m` the mean value of `T`'s activators in the profile; `$d_T` likewise with its inhibitors; input nodes in the profile take `v` as initial state |
| `mutants` | `v=0`: `$u_X = 0` (locked OFF); `v=1`: `$d_X = 0` (locked ON); initial state = `v` |

* `f` is `rate_factor`, required with a `rates_basic` or `rates_advanced` profile
  and greater than 1 (the papers use 100: rates then range from 1/100 to 100 times
  their base value). `v = 0.5` leaves the rates unchanged.
* **At most one profile per kind** per patient, and the patient must be in each.
* **Initial states of the model's `.cfg` are kept** unless you pass
  `reset_inputs_to` (the original PROFILE script forces inputs to 0.5; pass 0.5
  to reproduce it).
* **Dual regulators** (non-monotone logic) count as both activator and inhibitor in
  `rates_advanced`; the preview says so.
* **Skipped, not failed:** a value is skipped and listed under `skipped` when its
  node has no `$u_`/`$d_` parameters (for `rates_basic`, `mutants`, and targets of
  `rates_advanced`), when its rate expression does not use them, or when its initial
  state is declared jointly with other nodes (`[A, B].istate`).
* Output nodes are not part of personalization; they are chosen when a cohort is run.

## 5. Cohort runs
`run_cohort` simulates a **WT reference** (the generic model) and then one personalized
model per patient, in a background pool, and returns immediately.
* **Outputs are required** (1 to 10 nodes; the engine tracks every combination of their
  states). `inspect_model` / `load_model` suggest the dead-end nodes.
* **Same settings for everyone.** WT and every patient use the same `sample_count`,
  `max_time`, `time_tick` and **seed** (defaults: the model's `.cfg`; seed 0 if it has none),
  so differences between patients come from their profiles. Override them in the call.
  Engine threads are forced to 1 inside the pool; `workers` sets how many run at once
  (default `min(4, CPUs)`).
* **Patients:** those present in **every** selected profile, in the first profile's order;
  the others are listed in `excluded_patients`. Restrict with `patients=[...]` or `first_n`.
  Patients with no value that changes the model are listed in `patients_without_values`
  (they match WT up to simulation noise).
* **Cost guard.** cost = simulations x `sample_count` x (`max_time`/`time_tick`) x nodes. Above
  2e10 (about 100 patients of the 98-node Fumia2013 model at its own settings, roughly one CPU
  minute on the development machine) the call is refused with the estimate; reduce the run or
  pass `confirm_large_run=true`.
* **One cohort at a time per session.** `get_cohort_status` shows done / failed / pending,
  elapsed and remaining time, and the first failures. `cancel_cohort_run` stops starting new
  simulations (those under way finish). Finished patients are saved as they complete.
* **Failures do not stop the cohort.** A patient whose simulation fails is recorded with the
  error and the engine's diagnostic. If the WT reference fails the run stops, since nothing
  could be compared. `resume_cohort_run` simulates only what is missing or failed, after
  checking the model and profiles by hash against the run's manifest.
* **Saved files** (see `list_generated_files`): `cohort_<id>_manifest.json` (model revision,
  profile hashes, parameters, outputs, settings, seed, engine versions, times, patients),
  `cohort_<id>_results.jsonl` (one record per simulation: final probability of each output
  being ON, the entropy `th`, time, duration), and output trajectories over time for WT and for
  the patients named in `keep_trajectories` (at most 20).
  `clean_generated_files` deletes them, so it is refused while a run is active.
* `keep_states=true` also stores, for every simulation, the probability of each combination of
  output states (e.g. `Apoptosis -- Proliferation`; up to 2^outputs per patient), for the optional
  state table of `export_cohort_results`. Off by default. `WT` is reserved: no patient may use it as an ID.

## 6. Results and analysis
The **score** of each output is the *marginal* probability that the output node is ON at the
last time point (0 to 1), as in the original PROFILE; it is not the probability of a combination
of outputs. `delta_<output>` is patient minus WT. All of it is read from the saved run, so it
works while the run is going (patients without a result are `pending`), after a cancel, and for
failed patients (kept with their error). Pending and failed patients enter no statistic.
* **`get_cohort_results(view=...)`**: `summary` (default) gives per output the WT value, n, mean,
  median, sd, min/max and the 5 highest and lowest patients; `page` gives rows (`offset`, `limit`
  at most 100, `sort_by` = `patient`, an output, `delta_<output>` or `th`, `descending`);
  `patient` (with `patient_id`) gives one patient and its trajectory if it was kept
  (`keep_trajectories` in `run_cohort`; thinned to 100 points).
* **`compare_groups(group_column, clinical_path | clinical_text, id_column?)`**: the clinical CSV needs
  a patient ID column (default: the first) and a categorical column. Per group and output: n, mean,
  median, sd, min, max; per output a two-sided Mann-Whitney U test (2 groups) or Kruskal-Wallis H test
  (3 or more). p-values are **not adjusted** for the number of outputs; groups below 5 patients are
  flagged. At most 20 groups: bin a continuous column first. Patients missing from the clinical table
  or with an empty/NA group are listed and left out. No survival analysis in this version.
* **`plot_cohort(kind=...)`**: `distribution` (a histogram per output, or violins by group, with the WT
  value as a line; at most 8 groups) and `heatmap` (patients by outputs, WT on top, at most 200
  patients; give `patients=[...]` for more). Pass `group_column` with a clinical table to group.
  The PNG is returned inline and saved in the session's files.
* **`export_cohort_results(format=...)`**: `csv` writes `cohort_<id>_cohort_results.csv` (WT row first, a
  `status` column, the outputs, the deltas, `th`) and, if the run kept states,
  `cohort_<id>_state_probabilities.csv`; `profile_txt` writes the original PROFILE file
  (`n_profile Patient_ID Time <outputs> TH`, tab-separated, WT as `n_profile` 0, patients numbered
  1..N in run order, no line for failed or pending patients) that the original R analyses read.
* Report differences with their size and the group sizes. A small p-value in a small group is weak
  evidence; these are model predictions.

## 7. Tools
* **Sessions:** `create_session`, `list_sessions`, `list_artifact_sessions`,
  `set_default_session`, `delete_session`
* **Model:** `load_model`, `inspect_model`
* **Profiles:** `load_profile`, `list_profiles`, `inspect_profile`
* **Personalization:** `preview_personalization`
* **Cohort:** `run_cohort`, `get_cohort_status`, `cancel_cohort_run`, `resume_cohort_run`
* **Results:** `get_cohort_results`, `compare_groups`, `plot_cohort`, `export_cohort_results`
* **Housekeeping:** `list_generated_files`, `clean_generated_files`
"""
