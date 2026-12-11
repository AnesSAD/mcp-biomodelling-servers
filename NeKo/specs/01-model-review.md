# 01 — Model review and curation

Status: Accepted (2026-12-11)

## Purpose

Lets the user see the network NeKo built, ask for changes, and have each
change (and, on request, each existing edge) checked against the databases
before it is applied. The user's validation of the result is recorded in the
handoff to MaBoSS.

## Background

Paths are relative to the repository root. `neko/` means the installed
library (`nekomata` 1.10.4, `.venv/lib/python3.13/site-packages/neko`).

### What happened in practice

In the PTEN / AKT1 / TP53 patient analysis (2026-12-10), OmniPath recorded the
edge PTEN→PDPK1 as a stimulation. PTEN works against PDPK1 activity: it
removes the PIP3 that PDPK1 needs. Nothing showed this to the user before the
model went to MaBoSS. The uncorrected model predicted *more* apoptosis after
PTEN loss (0.36 → 0.46). With `PDPK1 = NOT PTEN`, it predicted apoptosis
falling to 0.

### What NeKo has today

- **Viewing.** `list_genes_and_interactions` (`NeKo/server.py:951`) and
  `filter_interactions` (`:1362`) return tables. Nothing draws the network:
  `NeKo/server.py:626` holds a `TO DO` for graphviz export. The only drawing
  is the history graph (`NeKo/services/history_rendering.py:15`, SVG through
  `pygraphviz`). The library's `NetworkVisualizer`
  (`neko/_visual/visualize_network.py:17`) imports IPython and
  `yfiles_jupyter_graphs` at module level.
- **Editing.**
  - `add_nodes` (`server.py:470`), `remove_gene` (`:532`),
    `remove_interaction` (`:589`), `remove_bimodal_interactions` and
    `remove_undefined_interactions`.
  - `edit_interactions` (`NeKo/tools/curation.py:69`) does `add` and
    `set_effect` between existing nodes only. Every edit needs at least one PMID
    or citation, and the expected `network_id` and `state_id`.
  - The library's `Network.add_node` (`neko/core/network.py:434`) refuses a
    gene that is absent from the network's database table: it warns and returns
    `False`.
  - Every change to the network is saved as a history state
    (`@_record_state_operation`).
- **Evidence.** `get_references` (`server.py:1247`) reads only edges already in
  the network.
  - No tool asks a database whether a given pair interacts.
  - The library has the building blocks:
    - `Connections.find_interactions(source, target)`
      (`neko/_methods/enrichment_methods.py:129`) over `network.resources`, the
      database table the network was built from;
    - `check_sign` (`neko/core/tools.py:68`);
    - `neko.inputs.signor()`, a SIGNOR table kept in a managed cache.
  - The live `omnipath` client (1.0.12) is installed.
- **Approval.** No code records it. `docs/wave2-neko-integration.md:3-5`:
  "Scientific authorization remains external to the API."
  - `export_neko_handoff` (`server.py:767`) writes a `NeKoToMaBoSSHandoffManifest`
    (`mcp_biomodelling_servers/handoff.py:458`): schema 2.0, or 2.1 with a
    curation history file.
  - Manifests are `extra="forbid"`
    (`mcp_biomodelling_servers/structured_outputs.py:15`), so a manifest with a
    new field fails to load in an older release.

## Proposal

The workflow is: show → (check) → propose → apply → … → validate → export.

### 1. `show_network`

```
show_network(session_id, highlight=None, offset=0, max_rows=100)
```

- Draws the current state as an SVG:
  - green arrow: stimulation;
  - red bar: inhibition;
  - grey dashed line: bimodal or undefined;
  - each edge labelled with its number in the table;
  - optionally, the given nodes and edges highlighted.
- The SVG is written as a session artifact and served as the resource
  `neko://session/{sid}/network/{network_id}/{state_id}.svg`. Each state
  has its own URI, so a picture is never stale.
- It returns:
  - the numbered edge table, paged at no more than 100 rows: number, source,
    target, sign, database, PMIDs (count and the first few), and origin
    (`resource`, `manual` or `user assertion`);
  - the node list;
  - `network_id` and `state_id`;
  - the validation status: never validated, validated at this state, or
    validated at an earlier state.
- Edge numbers are valid for one `state_id` only. Every request that uses a
  number also passes the `state_id`.

### 2. `check_interactions` (read-only)

```
check_interactions(session_id, pairs=None, existing="none"|"all"|[edge numbers],
                   databases=["omnipath", "signor"], verify_pmids=True)
```

- It looks up each directed pair: the user's pairs, or the network's existing
  edges. Checking existing edges is the audit, and it runs only when asked.
- Sources:
  - **OmniPath**, live: post-translational interactions restricted to the
    UniProt IDs of the pair. Returns sign, resources (SIGNOR, Reactome, …) and
    PMIDs.
  - **SIGNOR**: the managed SIGNOR cache from `neko.inputs.signor()`. Returns
    sign, mechanism, and whether the interaction is direct.
  - **PubMed** (`verify_pmids`): one `esummary` call through NCBI E-utilities
    for all the PMIDs. It confirms each one exists and returns its title. The
    request carries a generic tool name only, with no email or user data.
- One verdict per pair:

  | Verdict | Meaning |
  |---|---|
  | `supported` | At least one database has the pair with the sign in question |
  | `sign_conflict` | The databases have the pair, but only with another sign |
  | `contested` | The databases disagree with each other on the sign |
  | `not_found` | No database has the pair in this direction. The reverse direction is reported if it exists |
  | `unavailable` | A database could not be reached; says which one. Never reported as `not_found` |

- PMIDs that PubMed does not know are flagged. A PMID that could not be checked
  is `unchecked`; this is not an error.
- Results are cached per session, so that a repeated audit does not query
  again. The `omnipath` client also keeps its own cache on disk.

### 3. `propose_curation` (nothing is applied)

```
propose_curation(session_id, expected_network_id, expected_state_id, changes)
```

Changes (at most 20 per proposal):

| Operation | Fields | What is checked |
|---|---|---|
| `add_edge` | source, target, effect, optional PMIDs | The pair, with that sign |
| `set_effect` | source, target, effect | The pair, with the new sign |
| `remove_edge` | source, target | Shows the support the edge has. No reason needed |
| `add_node` | gene, optional edges | Candidate edges between the gene and every existing node, from the databases, listed for the user to pick from. Also the edges the user names |
| `remove_node` | gene | Shows the node's edges and their support. No reason needed |
| `replace_node` | old, new | Every edge of `old` is moved to `new` and looked up for `new` |

- It returns a `proposal_id`, then for each change: the verdict, the database
  rows, and whether it needs the user's confirmation.
- A change needs confirmation when it adds or keeps an edge whose verdict is
  not `supported`.
- The proposal is kept in the session, tied to `network_id` and `state_id`.
  Any later change to the network makes it stale.

### 4. `apply_curation`

```
apply_curation(session_id, proposal_id, confirmations={change: "user's words"},
               accepted_suggestions={change: [candidate numbers]})
```

- Refused if:
  - the proposal is stale;
  - a change that needs confirmation has none;
  - an `add_node` has neither accepted candidates nor edges named by the user;
  - an accepted candidate edge touches a node that a later change of the same
    proposal removes or replaces. The edge would be lost, so these go in
    separate proposals.
- How each change is applied:
  - **`add_edge` and `set_effect`** go through the library's `edit_interactions`.
    - Supported change: the evidence is the database PMIDs and resources.
    - Confirmed but unsupported change: the evidence is
      `citations = ["User assertion (not supported by databases): <user's
      words>"]`, and its summary gives the database verdict.
  - **Removals**: `network.remove_edge` and `network.remove_node`.
  - **`add_node`**: `network.add_node`, then the edges the user kept.
  - **`replace_node`**: add the new node, add the moved edges, then remove the
    old node.
- All changes are applied, or none: if one fails, the network goes back to the
  state of the proposal through `navigate_network_history`.
- It returns the new `state_id`, the changes made, and `details_uri`.

### 5. `record_validation`

```
record_validation(session_id, expected_network_id, expected_state_id, statement)
```

- Stores `{network_id, state_id, statement, recorded_at}` in the session. The
  `statement` is the user's own words, for example "validated, OK to
  simulate". It does not change the network.
- `export_neko_handoff`:
  - writes the record into the manifest as `user_validation`;
  - warns, without blocking, when the exported state was never validated or
    differs from the validated state.
- `show_network` and `status` report the validation status.

### Code layout

- **New services**:
  - `NeKo/services/interaction_lookup.py`
  - `NeKo/services/pubmed.py`
  - `NeKo/services/network_rendering.py`
- **Tools**: `NeKo/tools/review.py`.
- **Session**: `NeKoSession` gains `proposals` and `validation`.
- **Outputs and handoff**:
  - Pydantic outputs;
  - the manifest field in `mcp_biomodelling_servers/handoff.py`;
  - `NeKo/guidance.py`, which describes the workflow above.
- **Tests**: `tests/test_neko_review.py`. It uses canned OmniPath, SIGNOR and
  PubMed responses, so CI needs no network. One live test is skipped when
  offline.

## Decisions

1. **Display.** **Decided (2026-12-11):** an SVG image with coloured signs, plus
   a numbered edge table.
2. **Changes allowed.** **Decided (2026-12-11):** add and remove edges, change a
   sign, add and remove nodes, replace a node.
3. **Databases.** **Decided (2026-12-11):** OmniPath (live), SIGNOR, and a
   PubMed check of the PMIDs.
4. **Unsupported changes.** **Decided (2026-12-11):** warn, then require the
   user's explicit confirmation. The change is recorded as a user assertion
   not supported by the databases.
5. **Approval.** **Decided (2026-12-11):** recorded, not blocking. The handoff
   carries it and warns when the exported state was never validated or has
   changed since.
6. **Audit of existing edges.** **Decided (2026-12-11):** on request only.
7. **Where the code goes.** **Decided (2026-12-11):** this repository's MCP
   server only. The `nekomata` library is not changed.
8. **Branch.** **Decided (2026-12-11):** `neko_validation`, from `mcp_PROFIL`.
9. **Replacing a node.** **Decided (2026-12-11):** its edges move to the new
   node, and each moved edge is looked up again for the new gene.
10. **New node.** **Decided (2026-12-11):** its candidate edges are suggested
    from the databases. The user picks which to keep and can name others.
11. **Flow.** **Decided (2026-12-11):** `propose_curation`, then
    `apply_curation`.
12. **Removals.** **Decided (2026-12-11):** no reason or evidence required. The
    database support is still shown.

13. **A new gene absent from the network's database.** `Network.add_node`
    refuses it. **Decided (2026-12-11):** it is added anyway, through the
    library's `from_sif` path, when OmniPath or SIGNOR knows the gene, and the
    result says so. Otherwise it is refused.
14. **Manifest compatibility.** **Decided (2026-12-11):** a new schema version,
    `2.2`, written only when a validation record exists. Exports without one
    stay at 2.0 or 2.1, unchanged. Releases ≤ 2.5.x then fail clearly on the
    version, instead of on an unknown field.
15. **What MaBoSS does with the validation.** **Decided (2026-12-11):** it keeps
    the record in the model's provenance and reports it on import: "validated
    by the user at NeKo state N: <statement>", or "not validated".
16. **Recording "replace".** **Decided (2026-12-11):** as its parts. The add,
    the moves and the remove are applied in order. Their edit records note
    "replace AKT1 → AKT2", and the result reports the final state. A single
    library operation would need a change to `nekomata` (decision 7).
17. **The OmniPath query.** **Decided (2026-12-11):** the `PostTranslational`
    dataset, which NeKo builds networks from, so that a verdict matches what
    NeKo would have built.

## Out of scope

- Editing the Boolean logic (AND/OR) of a node. That belongs to MaBoSS
  (`change_maboss_rule`).
- Databases other than OmniPath and SIGNOR, such as PhosphoSitePlus, HuRI or
  literature mining. Reading the abstracts behind the PMIDs.
- Blocking the export until the model is validated (decision 5).
- Changes to the `nekomata` library (decision 7).
- Interactive editing in a browser: the user reviews through the agent.
