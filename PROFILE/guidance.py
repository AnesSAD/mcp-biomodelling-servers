"""Model-facing operating guidance for the PROFILE MCP server."""

PROFILE_SERVER_INSTRUCTIONS = (
    "Create one session per generic Boolean model and pass `session_id` explicitly "
    "when several are active. Load the generic MaBoSS model with `load_model`, "
    "then read what PROFILE derived from it (node kinds, regulators, nodes that "
    "cannot receive rate changes) with `inspect_model`. Load each patient profile "
    "CSV with `load_profile` (a name and a kind) and read its validation report "
    "(dropped columns, columns without effect, patient coverage) before using it. "
    "Output nodes must be chosen before any simulation. Personalized "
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

> **Implementation status.** Model loading, model inspection and profile loading
> are available. Personalization, cohort simulation, treatment screening and
> handoffs are added in later releases of this server.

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

## 4. Tools
* **Sessions:** `create_session`, `list_sessions`, `list_artifact_sessions`,
  `set_default_session`, `delete_session`
* **Model:** `load_model`, `inspect_model`
* **Profiles:** `load_profile`, `list_profiles`, `inspect_profile`
* **Housekeeping:** `list_generated_files`, `clean_generated_files`
"""
