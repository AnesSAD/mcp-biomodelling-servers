# 01 — Model input

Status: Accepted (2026-12-09)

## Purpose

Defines how the generic model enters the server, what the server extracts from
it, and what it checks before any personalization.

## Background

`MaBoSS_specific.py` (reference commit `87db279`):

- **Location.** The model is found by name in `Models/<model>/<model>.bnd`
  and `.cfg` (lines ~99–110). A `.bnet` file is detected, but conversion is not
  implemented; the script exits.
- **Node classes.** These come from regular expressions on the line after
  `Node X {` (lines ~117–127). `logic = (0);` or `logic = (1);` marks a
  *constant* node. `logic = (X);` marks an *input* node, whose default initial
  probability is 0.5.
- **Regulatory graph.** It is read from an optional `<model>.reggraph` file,
  one `target action player` per line with `->` or `-|` (lines ~165–175). It
  is used for two things:
  - **Default outputs**: nodes that are targets but never players (dead-end
    nodes).
  - **`rates_advanced`**: the activators and inhibitors of each node
    (spec 03).
- **Default outputs** when there is no `.reggraph` and no `-o`:
  `Proliferation, Apoptosis` (line 179).
- **MaBoSS executable.** Chosen by node count: ≤64 nodes uses `MaBoSS`, ≤150
  uses `MaBoSS_150n`, and anything larger is refused (lines ~133–146).

The MaBoSS server of this suite already loads `.bnd`/`.cfg` through pyMaBoSS
(`MaBoSS/server.py::build_simulation`). It accepts inline text for hosts that
sandbox each server (`mcp_biomodelling_servers/inline_sources.py::resolve_source_path`),
and it imports typed handoffs (`mcp_biomodelling_servers/handoff.py`). The
bundled `cmaboss` engine has no 64/150-node limit to manage by hand.

## Proposal

### Accepted sources (exactly one per load)

1. `bnd_path` + `cfg_path`: local files.
2. `bnd_text` + `cfg_text`: inline content, stored in the session's artifact
   directory via `resolve_source_path`.
3. A MaBoSS handoff manifest or bundle (spec 08).

`.bnet` input is not accepted. The agent converts it first with MaBoSS
`bnet_to_bnd_and_cfg`.

### What the server extracts at load time

- **Nodes**, and for each node:
  - its **kind** from its logic: `input` (`logic = X;`), `constant`
    (`logic = 0|1;`) or `regulated` (anything else), plus whether the `.cfg`
    declares it an **output** (`is_internal = 0`). Kind and output are
    independent;
  - its rate parameters, i.e. whether the node has `$u_<node>` / `$d_<node>`
    parameters (needed by `rates_basic`, `rates_advanced`, and `mutants`; see
    spec 03);
  - its initial state as declared in the `.cfg`.
- **Regulatory graph**, derived from each node's `logic` expression, with one
  role per regulator:
  - *activator*: turning it ON never turns the node OFF;
  - *inhibitor*: turning it ON never turns the node ON;
  - *dual*: both can happen (non-monotone logic such as `A ^ B`); its role is
    decided in spec 03.

  Roles come from the **truth table** of the logic, not from counting `!`.
  The original models write logic as redundant truth tables (e.g. Fumia 2013:
  `(IKK&E_cad&!Snail) | (IKK&!E_cad&!Snail) | …`), where counting `!` would
  mark 66 % of Fumia's edges as dual. Variables that never change the result
  are not regulators. A node is its own regulator when its own value changes
  the result, so an input `X` activates itself (revised 2026-12-10, see below).
  Logic with more than 20 variables falls back to the signs of each
  occurrence and is flagged `syntactic`.
  This removes the need for a separate `.reggraph` file; one can still be
  supplied to override the derived graph (decision 1).
- **Dead-end nodes**: regulated nodes that are never a regulator of another
  node. These are the suggested outputs (spec 01 decision 2: no default).
- **Model revision**: a hash of the loaded content, used to tie profiles,
  runs, and exports to the exact model (same idea as `model_revision` in
  `MaBoSS/services/model.py`).

### Checks

- The model parses with pyMaBoSS.
- Report the nodes that have no `$u_`/`$d_` parameters. They can still get
  initial conditions, but not rate-based personalization or mutants (spec 03).
- Report the simulation settings (`max_time`, `sample_count`, `time_tick`,
  `thread_count`). `sample_count` matters for cohort cost (spec 04).

### Validation against the original models

On the commit referenced by this spec, the graph derived from the logic is
**identical to the original `.reggraph`** for Fumia2013 (98 nodes) and Zanudo
(73 nodes), with no dual regulator. This is checked by the parity study (spec 10).

**Revised 2026-12-10 (parity study).** This spec first said that self-regulation
was ignored. The original counts it in `rates_advanced`: on Fumia2013 it scales
the rates of 9 self-regulating nodes (6 of them inputs). Ignoring it made all 20
reference patients differ. Self-regulation is now part of the graph, from the
logic or from a `.reggraph`; it does not stop a node from being a dead end.

### One model per session

A session holds exactly one generic model. Loading another model into the same
session is refused. The agent creates a new session instead, so that profiles
and runs always refer to one model revision.

## Implementation notes

- Handoff input (decision 3) is implemented with spec 08, once the
  `maboss-to-profile` type exists. Until then, a model is loaded from paths or
  inline text.
- `inspect_model` pages through nodes (≤100 per call) in addition to taking
  explicit names (≤25), so that an agent can discover node names.

## Decisions

1. **Regulatory graph source.** **Decided (2026-12-09):** derived from the BND logic.
   An optional `.reggraph` file (original format: `target action player`)
   overrides the derived graph when supplied.
2. **Default output nodes.** **Decided (2026-12-09):** no default. The agent must
   choose outputs before any simulation; the server suggests the dead-end
   nodes.
3. **Handoff input in V1.** **Decided (2026-12-09):** yes, through a new
   `maboss-to-profile` handoff type (spec 08).
4. **Shared model code.** **Decided (2026-12-09):** the pieces shared with the MaBoSS
   server (model revision hash, node inspection) move to
   `mcp_biomodelling_servers/` and both servers use them.

## Out of scope

Editing logical rules, adding readouts, converting `.bnet` (all MaBoSS server).
