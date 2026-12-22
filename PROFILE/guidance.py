"""Model-facing operating guidance for the PROFILE MCP server."""

PROFILE_SERVER_INSTRUCTIONS = (
    "Create one session per generic Boolean model and pass `session_id` explicitly "
    "when several are active. Load the generic MaBoSS model with `load_model`, "
    "then read what PROFILE derived from it (node kinds, regulators, nodes that "
    "cannot receive rate changes) with `inspect_model`. Load each patient profile "
    "CSV with `load_profile` (a name and a kind) and read its validation report "
    "(dropped columns, columns without effect, patient coverage) before using it. "
    "When the user has mutation and copy-number files instead of a profile, "
    "`build_mutant_profile` makes the `mutants` profile from them, and from an RNA "
    "expression matrix `build_rna_profile` makes a normalized and a binary profile. Then "
    "check a patient's personalization with `preview_personalization` (it lists "
    "every change; nothing is simulated). Simulate the cohort with `run_cohort` (output nodes are "
    "required; it runs in the background, follow it with `get_cohort_status`), then read "
    "it with `get_cohort_results`, compare clinical groups with `compare_groups`, draw it "
    "with `plot_cohort` and write it out with `export_cohort_results`. Rank candidate "
    "treatments on the personalized models with `screen_treatments` (an objective such as "
    "Apoptosis up and Proliferation down is required; it runs in the background, follow it "
    "with `get_screen_status` and read it with `get_screen_results`). A model can also come "
    "from MaBoSS (`import_maboss_handoff`), and one patient's model can be sent to files, "
    "MaBoSS or PhysiCell with `export_patient_model`. To work out how mutations become 0/1 calls "
    "with the user, open a workspace of interpretation rules with `open_workspace`, read it with "
    "`list_rules`, `propose_rule` what the user asks for and show its effect with `preview_rules`; "
    "a proposed rule stays pending, does nothing, and only the user can accept it (these tools "
    "preview: they do not yet build a profile or run a cohort). Personalized "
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

## 1. Recommended workflow
1. **Session:** `create_session()`: one session per generic model.
2. **Load the model:** `load_model(bnd_path=..., cfg_path=...)`, or pass the file
   content as `bnd_text` / `cfg_text` when this server cannot read your files.
   A session holds exactly one model; use a new session for another model. A model
   coming from MaBoSS can be loaded with `import_maboss_handoff` instead (section 8).
3. **Read the report:** node counts by kind, the suggested output nodes, nodes
   without `$u_X`/`$d_X` rate parameters, nodes with dual regulators, and the
   simulation settings.
4. **Inspect nodes:** `inspect_model(nodes=[...])`, or page through all nodes
   with `offset`/`limit` and an optional `kind` filter.
5. **Load profiles:** `load_profile(name, kind, csv_path=... | csv_text=...)`, one
   call per file; read the validation report (section 3). From mutation and
   copy-number files, use `build_mutant_profile` instead; from an RNA expression
   matrix, `build_rna_profile` (section 3).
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
10. **Screen treatments:** `screen_treatments(objective=[...], profiles=[...] | cohort_run_id=...,
    treatments=[...] | candidate_nodes=[...])`, then `get_screen_status()` and
    `get_screen_results()`. See section 7.
11. **Export a patient's model:** `export_patient_model(patient_id, profiles=[...], format=...)`.
    See section 8.

## 2. What PROFILE derives from the model
* **Node kind.** `input`: rule is the node itself (an external signal).
  `constant`: rule is `0` or `1`. `regulated`: anything else. `declared_output`
  says whether the `.cfg` marks the node as an output (`is_internal = 0`).
* **Regulators.** From each node's logic, by its truth table: an *activator*
  never switches the node OFF when turned ON, an *inhibitor* never switches it
  ON, a *dual* regulator does both (non-monotone logic such as XOR). Variables
  that do not change the result are not regulators. A node is its own regulator
  when its own value changes the result: an input `X` activates itself, so
  `rates_advanced` also scales its rates, as the original PROFILE does.
  Self-regulation does not stop a node from being a suggested output. For rules
  with more than 20 variables the signs of the occurrences are used instead
  (`regulation_method = "syntactic"`).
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

### Building a mutant profile from omics files
`build_mutant_profile(name, mutations_path=..., cna_path=..., mapping_path=...)`
makes a `mutants` profile from a MAF mutation file and/or a discrete (GISTIC)
copy-number matrix, as cBioPortal distributes them, and loads it. Files are read
from paths only. The rules are those of the original PROFILE:

1. Truncating mutations (nonsense, frameshift, splice site, translation start): 0.
2. A variant listed in OncoKB takes its effect (loss of function 0, gain 1),
   even if it truncates the protein or is silent.
3. Otherwise, in a driver gene (q-value <= 0.1) and only if SIFT says
   deleterious or PolyPhen damaging: oncogene 1, tumour suppressor 0.
4. Within one patient and gene, a value beats none and 0 beats 1.
5. Copy number: +2 gives 1, -2 gives 0, anything else nothing.
6. With both files, the mutation wins and only patients present in both are
   kept. Genes are then mapped to nodes: all genes of a node must agree.

* `oncokb_path` and `drivers_path` are optional and **supplied by the user**
  (OncoKB has its own licence; none is shipped). Without them, rules 2 and 3 do
  not apply: say so to the user, using the unassigned count of the report.
* `mapping_path` is needed unless node names are gene symbols.
* TCGA mutation barcodes are longer than copy-number sample IDs: pass
  `sample_id_length=15`.
* `symbols_path` (HGNC table) renames old symbols in the copy-number file; a model
  gene listed under an old name is otherwise missed.
* Read the report: records per rule, conflicts, patients left out, and the same
  validation as `load_profile`. The profile is also written as a CSV.

### Building RNA profiles from an expression matrix
`build_rna_profile(name, expression_path=..., transform=..., mapping_path=...)`
reads a cBioPortal expression matrix (genes x samples) and loads up to two
profiles: `<name>_norm`, values in [0, 1] (kind `rates_basic` by default), and
`<name>_bin`, 0/1/NA (kind `init_cond` by default). The rules are those of the
original PROFILE. Each gene of the model is classified over the cohort:

1. **Discarded**: range below a tenth of the median range of all genes of the
   matrix, or over 95% zeros. No value.
2. **Bimodal**: bimodality index > 1.5, dip test p < 0.05 and excess kurtosis
   < 1. Normalized: probability of the high mode of a two-Gaussian mixture;
   binary: the values the mixture assigns confidently.
3. **ZeroInf**: density peak below that threshold. Normalized: linear between
   the 1% and 99% quantiles, clipped.
4. **Unimodal**: the rest. Normalized: sigmoid around the median (slope from the
   MAD).
   For ZeroInf and Unimodal genes, binary values are only the outliers: 1 above
   Q3 + IQR, 0 below Q1 - IQR; most patients are NA.

* **Give the whole matrix**, not only the model's genes: the threshold is
  computed over every gene.
* `transform='log2p1'` for raw RNA-seq counts or RSEM values (TCGA);
  `'none'` for microarrays or data already on a log scale (METABRIC). Ask the
  user if unsure.
* `reference_path` (optional, e.g. normal tissue): categories and thresholds come
  from it and patients are scored against it.
* Genes are mapped to nodes as in the original: the mean for normalized values,
  agreement of all genes for binary values.
* Read the report: the category of each gene of the model (and why discarded
  genes were dropped), genes missing from the matrix, then each profile's
  validation. Typical use: the normalized profile as `rates_basic` (with
  `rate_factor` 100, the papers' value); the binary one as `init_cond`, or
  `mutants` to lock nodes.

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

## 7. Treatment screening
`screen_treatments` asks which perturbations of a patient's model move chosen outputs the way you
want, for one patient, several, or a whole cohort.
* **A treatment** is a named set of node perturbations (1 to 5 nodes): `inhibit` locks the node OFF,
  `activate` locks it ON (`strength` must be 1.0; partial effects are not supported). It is applied
  **after** personalization, so it overrides what the patient's profile says about those nodes, and it
  works on any node, including nodes without `$u_X`/`$d_X` parameters. Give explicit `treatments`
  (`{name?, perturbations: [{node, effect}]}`; a missing name becomes e.g. `inhibit PI3K + inhibit AKT`),
  or `candidate_nodes` with `mode` `single` (one treatment per node) or `pairs` (every pair of at most
  20 nodes = 190 treatments) and an `effect`. At most 500 treatments. You supply node names: there is no
  drug-to-node mapping.
* **Objective** (required): outputs with a direction, e.g. `Apoptosis: increase`, `Proliferation: decrease`
  (1 to 10 outputs; they are the outputs simulated). For each (patient, treatment): `outputs` (the marginal
  probability of each being ON at the last time point), `delta` (that minus the patient's untreated
  model) and `score`, the mean of the deltas signed +1 (increase) or -1 (decrease): **higher is better**.
  A warning appears when a perturbed node is also an objective output: a locked output just takes the lock.
* **Targets:** give `profiles` (+ `rate_factor`, `reset_inputs_to`, `patients` or `first_n`, settings), or
  `cohort_run_id` to reuse that run's profiles, `rate_factor`, `reset_inputs_to`, patients and settings
  (then omit those; you may narrow `patients` / `first_n` and override a setting). The screen simulates its own
  baselines; it does not read the cohort's. All simulations share one seed.
* **Cost.** Simulations = patients x (treatments + 1): each patient's untreated model, then every treated
  one. The cohort cost guard applies to that total (refusal with the estimate; `confirm_large_run=true`).
* **Background, like a cohort run.** `screen_treatments` returns a `screen_id`; `get_screen_status` shows
  baselines and treated simulations done / failed / pending, elapsed and remaining time and the first
  failures; `cancel_screen` and `resume_screen` work as for cohorts (same checks by hash). Baselines are
  simulated first: if none succeeds the screen fails; a patient whose baseline failed has its treatments
  **blocked** (not simulated) until `resume_screen` retries it. One background job (cohort run or screen)
  per session at a time.
* **Files:** `screen_<id>_manifest.json` (model revision, profile hashes, objective, treatments, settings,
  seed, engine versions, times, patients) and `screen_<id>_results.jsonl` (one record per simulation).
* **`get_screen_results(view=...)`**, from the saved journal, so it works while the screen runs (pending,
  blocked and failed simulations enter no statistic): `cohort` (default) ranks treatments by mean score
  with the median, the fraction of patients improved, the number of patients with a result and the mean
  change per output; `patient` (with `patient_id`) ranks every treatment for one patient. Pages: `offset`,
  `limit` (at most 100).
* **Reading a ranking.** `fraction_improved` counts patients whose score is above `min_effect` (default 0).
  Results come from sampled simulations, so the score of an ineffective treatment is rarely exactly 0 and,
  with the default, it can still "improve" some patients through noise alone. `noise_floor` (about
  1.4/sqrt(sample_count) for one output) is a conservative bound on that noise, since all simulations share
  one seed: treat changes below it with caution, raise `min_effect` towards it, or raise `sample_count`,
  before ranking close treatments. Report the size of effects and the number of patients. These are model
  predictions: they do not establish that a drug or a patient would respond this way.

## 8. Handoffs with MaBoSS and PhysiCell
* **From MaBoSS.** In MaBoSS, `export_maboss_profile_handoff()`; here,
  `import_maboss_handoff(manifest_path=...)` in an empty session. Checksums are verified and the
  manifest becomes the recorded parent of every patient model exported from the session.
* **One patient's model out.** `export_patient_model(patient_id, profiles, rate_factor?,
  reset_inputs_to?, treatment?, format=..., outputs?)` writes the model that cohort runs and screens
  simulate: **pass the same profiles, `rate_factor` and `reset_inputs_to` as the run**. Simulation
  settings in the written `.cfg` are the generic model's, not a run's.
  - `format="bnd_cfg"` (default): `.bnd`, `.cfg` and a `.provenance.json`.
  - `format="maboss_handoff"`: then MaBoSS `import_profile_handoff`, to inspect or edit it.
  - `format="physicell_handoff"` (needs `target_cell_type`, and `biological_context` unless the
    imported model had one): then PhysiCell `import_maboss_handoff`.
* **What travels.** The patient ID, profile names and hashes, `rate_factor`, `reset_inputs_to`, the
  treatment and the list of changes and skipped values. No profile table is shipped.
* **Identifiers.** The patient ID is a cohort identifier. `pseudonymize=true` writes a random
  pseudonym instead (the same one for a patient throughout the session); tell the user which patient
  it stands for, since the files do not say.
* **Sandboxed hosts** (servers cannot read each other's files): call `export_handoff_bundle` on the
  producing server and pass the result as `handoff_bundle` to the importing tool.

## 9. Interpretation rules (work in progress)
How mutations become 0/1 calls is a set of rules the user can read and change. These tools let
you take part, never decide: **you can propose a rule; only the user can accept it.**

* `open_workspace(path, mutations_path=..., mapping_path=..., ...)` opens a folder holding
  `rules.yaml` and remembers the data files (also `cna_path`, `oncokb_path`, `drivers_path`,
  `symbols_path`, `sample_id_length`). A new folder starts with five ready-made rules, all switched off.
* `list_rules` shows each rule: author, status (`active` or `pending`), on/off, conditions.
  Only active rules that are on are run.
* `propose_rule(id, name, value, request, ...)` stores a rule as **pending**. Put the user's own words in
  `request`. Conditions are fields (genes, variant classes, protein changes, predictions, driver role,
  copy number); blank means any, a list matches any item, every filled field must match. If the user's
  request cannot be written with these fields, say which part cannot and propose the nearest rule: do
  not approximate silently. An existing rule is never replaced; use a new id.
* `preview_rules(rule_id)` shows what the rule would change (calls it makes, patients and nodes, nodes that
  stay missing because their genes disagree), as if it were accepted. It needs the model loaded. Nothing
  is simulated or saved.
* To accept, the user runs `mcp-profile-server accept --workspace DIR RULE_ID` (it shows the rule and asks).
  Tell the user this; do not try to work around it by editing `rules.yaml` or its `.accepted.json`: a rule
  changed there goes back to pending.
* **Not yet connected:** these tools do not build a profile from the rules, and `run_cohort` does not use
  them. Say so rather than implying a cohort reflects the rules.
* A Tier 1 call is what OncoKB asserts (when the user supplied its table); a Tier 2 call is a rule. Tier 1
  wins variant by variant, 0 beats 1 within a patient and gene, and a mutation value beats copy number.

## 10. Tools
* **Sessions:** `create_session`, `list_sessions`, `list_artifact_sessions`,
  `set_default_session`, `delete_session`
* **Model:** `load_model`, `import_maboss_handoff`, `inspect_model`
* **Profiles:** `load_profile`, `build_mutant_profile`, `build_rna_profile`, `list_profiles`,
  `inspect_profile`
* **Personalization:** `preview_personalization`
* **Interpretation rules:** `open_workspace`, `list_rules`, `propose_rule`, `preview_rules`
* **Cohort:** `run_cohort`, `get_cohort_status`, `cancel_cohort_run`, `resume_cohort_run`
* **Results:** `get_cohort_results`, `compare_groups`, `plot_cohort`, `export_cohort_results`
* **Treatments:** `screen_treatments`, `get_screen_status`, `cancel_screen`, `resume_screen`, `get_screen_results`
* **Handoffs:** `export_patient_model`, `export_handoff_bundle`
* **Housekeeping:** `list_generated_files`, `clean_generated_files`
"""

PROFILE_PERSONALIZATION_METHODS = "# PROFILE personalization methods\n\n" + PROFILE_AGENT_MANUAL[
    PROFILE_AGENT_MANUAL.index("## 3. Patient profiles") : PROFILE_AGENT_MANUAL.index("## 5. Cohort runs")
]
