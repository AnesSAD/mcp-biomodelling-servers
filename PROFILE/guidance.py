"""Model-facing operating guidance for the PROFILE MCP server."""

PROFILE_SERVER_INSTRUCTIONS = (
    "Create one session per generic Boolean model and pass `session_id` explicitly "
    "when several are active. Load the generic MaBoSS model with `load_model`, "
    "then read what PROFILE derived from it (node kinds, regulators, nodes that "
    "cannot receive rate changes) with `inspect_model` before using patient "
    "profiles. Output nodes must be chosen before any simulation. Personalized "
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

> **Implementation status.** Only model loading and inspection are available.
> Profile loading, personalization, cohort simulation, treatment screening and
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

## 3. Tools
* **Sessions:** `create_session`, `list_sessions`, `list_artifact_sessions`,
  `set_default_session`, `delete_session`
* **Model:** `load_model`, `inspect_model`
* **Housekeeping:** `list_generated_files`, `clean_generated_files`
"""
