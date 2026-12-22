# 12 — Interpretation rules and the workbench

Status: Accepted (2026-12-21); Tier 1 sources amended 2026-12-22 (RU-5)

## Purpose

Defines a layer on top of the PROFILE server that makes the **mutation
interpretation step** explicit, editable and traceable, and gives it an
interactive window.

Specs 01–11 take profiles as given: a profile CSV arrives with its 0/1 calls
already made, or `build_mutant_profile` (spec 11) makes them with a fixed,
hard-coded procedure. Neither lets a user see *why* a node was called 0, nor
change the reasoning and compare the consequences. This spec adds:

- **interpretation rules**: an editable, versioned set of conditions that turn
  raw variants into node calls, in two tiers;
- a **rules engine** that applies them and records, for every call, the variant
  and the rule behind it;
- a **workbench**: a local window showing the network graph, the rules, a
  preview of their impact, the simulated results painted on the graph, and the
  history of runs;
- **MCP tools** so an agent can take part in the same session.

## Background

### Where the interpretation step sits

The original PROFILE pipeline has two steps (spec 00). Step 1 turns raw omics
into per-patient tables on the model's nodes; step 2 personalizes and simulates.
V1 of this server implements step 2, and spec 11 ported the mutation and CNA
part of step 1 as `build_mutant_profile`.

That port is faithful to the original notebooks
(`Scripts/Profiles/Fumia_*_profiles.Rmd`, commit `87db279`), and faithfully
inherits their rigidity. In `PROFILE/services/omics.py` the procedure is fixed
in code:

1. a truncating variant (`Nonsense_Mutation`, `Frame_Shift_Del`,
   `Frame_Shift_Ins`, `Splice_Site`, `Translation_Start_Site`) gives 0;
2. an OncoKB entry whose mutation effect contains `Gain` gives 1 or `Loss`
   gives 0, overriding the above;
3. a SIFT-deleterious or PolyPhen-damaging variant in a gene listed as an
   oncogene gives 1, or as a tumour suppressor gives 0, for variants no earlier
   step touched.

`MutationCounts` reports how many calls each step produced, but not *which*
call came from where. Nothing can be switched off, reordered or added, and the
reasoning cannot be inspected per patient and gene.

### Why it matters

Experience on a BRAF melanoma/CRC cohort (Béal et al., *PLoS Comput Biol* 2021)
showed the simulation half of this server reproduces published results when fed
the authors' profiles — a mean absolute difference of about 0.005, the size of
the sampling noise. The divergence from the paper came from the interpretation
step alone: additional rules (truncating, PolyPhen) added 84 calls on the
authors' nodes, plus calls on 13 nodes the authors never constrain.

In other words, the step that is currently least visible is the step that moves
the results most. That data is not in this repository and this spec does not
depend on it; the episode is recorded here as the motivation.

### What already exists and is reused

| Piece | Where | Reused how |
|---|---|---|
| Model loading, node kinds, regulators | `services/model.py`, spec 01 | Unchanged; the graph is drawn from it |
| NeKo → MaBoSS → PROFILE model path | `import_maboss_handoff`, spec 08 | The generic model may arrive this way |
| Profile parsing, validation, gene→node aggregation | `services/profiles.py`, spec 02 | Unchanged; the engine produces a `Profile` through `build_profile` |
| OncoKB, driver and symbol table readers | `services/omics.py` | `read_oncokb`, `read_drivers`, `read_symbols` reused as-is |
| The faithful port | `build_mutant_profile` | Left untouched (decision 6) |
| Personalization, cohort runs, screening | specs 03–06 | Called as Python, not over MCP |
| One background job per session | `session_manager.py` | A workbench run is such a job |

## Proposal

### 1. Pipeline

```
NeKo network ──► MaBoSS handoff ──┐
                                  ├─► generic model ─┐
model files (.bnd/.cfg, .bnet) ───┘                  │
                                                     ▼
raw variants (MAF) ─┐                        ┌── Tier 1: what OncoKB asserts
copy number (GISTIC)─┼─► rules engine ◄──────┤
                    │                        └── Tier 2: the user's rules
                    │                                     ▲
                    │                        proposed in plain language,
                    │                        stored as fields, accepted by the user
                    ▼
        gene calls (+ provenance) ─► node calls ─► mutants profile
                                                         │
                               RNA profile ──────────────┤
                                                         ▼
                                     personalization ─► cohort run ─► results
                                                         │
                                                         ▼
                                     graph + table + run history (workspace)
```

The tool is **generic**: any MaBoSS model, any cohort, patients throughout. No
model, gene set, treatment or readout is hard-coded.

### 2. Vocabulary

Added to spec 00's glossary:

| Term | Meaning |
|---|---|
| **Interpretation rule** | A condition on variants plus the value it sets (0 or 1). Distinct from a *logical rule*, which is the model's own logic and is never edited here. |
| **Call** | One 0/1 value an interpretation rule produces for one patient and one gene, before aggregation to a node. |
| **Tier 1** | Calls that OncoKB asserts, from mutations and from copy number. Read-only, wins conflicts, may be absent. |
| **Tier 2** | The user's rules. They fill Tier 1's blanks only. |
| **Workspace** | The folder holding `rules.yaml`, input checksums and run history. One session may have it open at a time. |
| **Workbench** | The local window onto a workspace. |
| **Exploratory run** | A run whose rules changed after an outcome comparison was read. The label is permanent. |

### 3. Rules

**RU-1 Shape.** A rule has: an id, a name, a tier, an on/off switch, an author
(user or agent), a status (`pending` or `active`), the plain-language request it
came from, and a condition expressed as fields:

| Field | Values | Blank means |
|---|---|---|
| Genes | a list of HUGO symbols | any gene of the model |
| Variant classes | a list, e.g. `Nonsense_Mutation` | any class |
| Except variant classes | a list, e.g. `Silent` | no exclusion |
| Protein changes | a list of exact changes, e.g. `V600E`; a leading `p.` does not matter | any change |
| Prediction | `SIFT:deleterious`, `PolyPhen:damaging` | any prediction |
| Driver role | `oncogene`, `tumour_suppressor` (from a 20/20+ table) | any role |
| Copy number | GISTIC `2` (amplification) or `-2` (deep deletion) | a variant rule |
| **Sets the gene to** | `0` or `1` | — (required) |

A list matches when any one of its items does; every filled field must match. A
rule that names protein changes needs a protein change column in the mutation
file (`MA:protein.change` or `HGVSp_Short`) and says so, with no calls, when
there is none. A rule with a copy-number level reads copy
number and never variants, so it cannot carry variant fields. Disjunction is
expressed by writing several rules. There is no expression language and no user-supplied code.

**RU-2 Plain language in, fields stored.** The user describes a rule in natural
language to an agent; the agent proposes the filled fields; the workbench shows
both the sentence and the fields; the user accepts. The engine only ever
executes fields, so a saved run replays without re-consulting a model.

**RU-3 Refusal over approximation.** When the fields cannot express the
request, the agent says which part it cannot express and offers the nearest
expressible rule. Splitting one request into several rules is allowed, each
shown to the user.

**RU-4 Tier 1 is OncoKB.** When OncoKB annotations are available (RU-5),
Tier 1 calls are produced by matching, in order:

1. the exact protein change (`BRAF_V600E`), as `read_oncokb` already keys them;
2. the general entry `Truncating Mutations`, for a variant in `TRUNCATING`;
3. the general entry `Oncogenic Mutations`, for any non-silent variant;
4. for copy number, the entries `Amplification` (GISTIC +2) and `Deletion`
   (GISTIC −2).

`Gain` in the mutation effect gives 1, `Loss` gives 0 (`Gain` wins if both
words appear, as in the original); an entry with neither gives no call. A
variant covered by a general entry counts as listed in OncoKB.

The matching is a setting, `oncokb_matching`: `exact` reproduces the original,
which matches exact protein changes only and has no OncoKB copy-number calls;
`with_general_entries` is the default and adds items 2 to 4. Each call's rule
is recorded as `oncokb`, `oncokb_truncating`, `oncokb_oncogenic`,
`oncokb_amplification` or `oncokb_deletion`, so the preview can report exact and
general matches separately.

**Unconfirmed.** That a real OncoKB download holds these general entries, under
these names, and uses the column names `read_oncokb` expects (`Gene`,
`Alteration`, `Mutation Effect`, the original notebook's format) has not been
checked against one. If the entries are absent, the general matching finds
nothing and does no harm. This must be confirmed on a real table before Tier 1
coverage is claimed.

**RU-5 Where Tier 1 comes from, and when it is absent.** OncoKB needs a
registered download or token and nothing is shipped. The source is chosen in
this order:

1. **A table**: the user supplies an OncoKB annotated-variants file. Offline
   and reproducible; it wins when both are available.
2. **The API**: a token found in an environment variable, never in a tool
   argument. The engine queries OncoKB only for the *distinct* variants of the
   cohort that fall on the model's genes, so no patient ID leaves the machine.
   The answers are saved in the workspace as an annotations file with its
   checksum and the OncoKB data version, and runs replay from that file, not
   from the API, so results do not drift as OncoKB is updated.
3. **Neither**: Tier 1 is empty and the calls come from Tier 2 alone. The
   workbench says so, marks every run "no curated base", and points out that
   the ready-made Tier 2 rules (RU-7) are off by default. It does not switch
   them on for the user.

The token is never written to `rules.yaml`, a run record, an export, a log or a
tool output. If an API lookup fails (bad token, rate limit, network), the run
does not start with a partial Tier 1: the user is told, and may choose
explicitly to continue on Tier 2 alone. Each run records its Tier 1 source:
`table`, `api` or `none`.

**RU-6 Conflicts.** Tier 1 wins over Tier 2 **variant by variant**: a Tier 2
rule only fills the variants Tier 1 has no call for. Across the variants of one
patient and gene, 0 beats 1, as `build_mutant_profile` does. Per patient and
gene the order is then: a value from a mutation (either tier), then a Tier 1
copy-number call, then a Tier 2 copy-number call. A mutation value always beats
copy number, as in the original, so a Tier 1 copy-number call does not override
a Tier 2 mutation call. The policy is not configurable in V1. Every overridden
call is kept with its reason (`applied` is false) and listed in the workbench.

**RU-7 Ready-made rules.** The non-OncoKB steps of the current procedure ship
as Tier 2 rules, switched **off** by default: `truncating` (truncating variants
give 0), `driver_oncogene` and `driver_suppressor` (predicted-damaging,
non-truncating, non-silent variants in driver genes give 1 or 0; the suppressor
wins), `amplification` (GISTIC +2 gives 1) and `deep_deletion` (GISTIC −2 gives
0). A rule with a driver role never applies to a variant OncoKB lists, even one
without a Gain or Loss, as in the original. Switching all of them on, in
`exact` mode, reproduces `build_mutant_profile` exactly (AC-1).

**RU-8 Storage.** Rules live in `rules.yaml` in the workspace, human-readable
and versionable. A rule is **active** only once accepted. Acceptance is a digest
of what the rule does (its value and conditions, not its name, request text or
on/off switch), kept in a sidecar `rules.accepted.json`. A rule added to the
file outside the workbench, or whose value or conditions are changed there,
loads as `pending`; a pending rule is never run. Ready-made rules count as
accepted while they match what the code ships. Anyone who can edit the sidecar
can accept a rule, so only the workbench is to write it (WB-5).

**RU-9 Preview.** Before any run, the preview reports, against the current
active set: patients and genes each rule changes, the resulting node changes,
and — separately — **nodes that stay NA** because the genes mapped to them
disagree. This last count is required: agreement-based aggregation
(`BINARY_KINDS` in `services/profiles.py`) is where a correct rule most often
appears to do nothing.

**RU-10 No manual overrides.** V1 has no per-patient, per-node override. Rules
only.

**RU-11 Mutations and RNA.** Only mutation and copy-number interpretation is
editable. An RNA profile is loaded as today; its settings are recorded with
each run but not editable in the workbench.

### 4. Provenance

**PR-1 Two levels.** For a selected patient, every node shows: the genes mapped
to it, each gene's call with the variant and the rule that produced it, the
tier, and the node value with the reason it is 0, 1 or NA.

**PR-2 Unreachable nodes.** Nodes that are not genes and carry no mapping —
complexes and phenotypes, common in NeKo-built models — are reported as
unmappable, so the user can see which nodes no rule can ever reach. The gene
mapping stays optional: a node whose name is a gene symbol maps to itself.

**PR-3 The faithful port stays.** `build_mutant_profile` keeps its behaviour
and its counts. The engine is new code beside it, sharing the table readers.

### 5. Graph and results

**GR-1** The graph is drawn from the loaded model: nodes and edges, with edge
sign taken from the logical rules via `services/regulation.py`.

**GR-2** Input nodes, constant nodes, multi-level nodes (`_b1`/`_b2`) and
output nodes are distinguished, using the kinds spec 01 already derives.

**GR-3** Clicking a node shows its logical rule, its mapped genes, and the
selected patient's provenance (PR-1).

**GR-4** After a run, nodes are coloured by mean activity. The view shows the
untreated state, the treated state, or the difference.

**GR-5** The cohort table lists, per patient: the constraints used with their
tier, the untreated and treated values of each output node, and the ratio.

**GR-6 Readout.** The user chooses the output nodes and one primary node per
project. Raw untreated and treated values are always shown. The ratio is
reported as undefined when the untreated value falls below a stated minimum,
rather than printed as a large or meaningless number.

**GR-7 Treatment.** One treatment per run: inhibition or activation of one or
more nodes, chosen by the user. Comparing many candidate treatments remains
`screen_treatments` (spec 06).

**GR-8 Outcome comparison.** Clinical or group comparison uses the existing
`compare_groups` (spec 05). No sensitivity or outcome data ever feeds the rules
automatically.

### 6. Runs, history and reproducibility

**RN-1 Workspace.** Rules, input checksums, run records and saved profiles live
in a workspace folder the user names. One session holds it open at a time;
nothing leaves the machine.

**RN-2 Record.** A run records: the full active rule set, the model revision,
the checksum of every input file (mutations, copy number, OncoKB, drivers,
symbols, RNA), the Tier 1 source and, for the API, the saved annotations file
and OncoKB data version, the simulation settings, the seed, the treatment, the output
nodes, the timestamp, and whether the user or the agent started it. Sessions
are in memory only (`session_manager.py`), so the workspace, not the session,
is what survives a restart.

**RN-3 Replay.** Any recorded run can be re-executed from its record and must
reproduce its results within the sampling noise.

**RN-4 Comparison.** Two runs can be compared: which rules differ, which calls
differ, and the change per patient. Differences below the noise threshold are
greyed out.

**RN-5 Noise threshold.** The threshold is **measured, not assumed**: the same
rule set is run twice under different seeds and the observed spread sets it.
Until measured it is shown as provisional. The 0.014 of the draft was never
derived and is not adopted.

**RN-6 Exploratory marking.** Once an outcome comparison has been read in a
workspace, any later rule change marks subsequent runs `exploratory`, in the
record and in exports. The label cannot be removed. There is no gate hiding the
data and no mandatory freeze: the audit trail replaces the ceremony.

**RN-7 Background.** A run is a background job with progress, one per session,
as `_admit` in `session_manager.py` already enforces.

**RN-8 Threshold choices are part of the rule set.** Any cutoff used to label a
patient (for example sensitive vs resistant) is recorded with the rules, not
chosen after the ratios are seen.

### 7. The workbench and packaging

**WB-1 One package.** The engine, the window and the MCP tools ship inside the
existing package. No separate service to deploy, and installation stays the
plugin/`uvx` install the other servers use.

**WB-2 Optional extra.** The web dependencies install as an extra
(`mcp-biomodelling-servers[workbench]`). The five servers share one dependency
list, so FastAPI and uvicorn must not become core dependencies. `open_workbench`
reports the install command when they are absent. MaBoSS needs nothing extra:
simulation uses the bundled `cmaboss`.

**WB-3 On demand.** `open_workbench` starts a local server in the same process
if it is not already running, on a free port, and opens the browser itself. The
window is static files plus a small JSON API.

**WB-4 Shared state.** The window and the MCP tools use the same session and
the same workspace in the same process. A rule added in the window is visible
to the agent; a rule the agent proposes appears as `pending` in the window.

**WB-5 Acceptance is the user's.** Accepting a rule exists only in the window,
behind a token minted per launch and never given to the agent, which is why
`open_workbench` opens the browser rather than returning a link carrying the
token. There is no `accept_rule` MCP tool. This is a guard against an agent
acting without the user, not a security boundary: an agent with shell access
could edit `rules.yaml` — and such edits load as `pending` (RU-8).

**WB-6 Remote use.** A `localhost` window only works when the server and the
browser are on the same machine. V1 is single-user and local: no
authentication, no hosted service, no remote API. Displaying the window inside
a chat client is a bonus where supported, never relied on.

### 8. MCP surface

Following spec 07's conventions (`domain_tool`, bounded tables, structured
outputs):

| Tool | Does | State |
|---|---|---|
| `open_workspace` | Open or create the folder holding `rules.yaml` and the saved data paths (RN-1) | built |
| `list_rules` | The active and pending rules, with author, status, on/off and conditions | built |
| `propose_rule` | Create a rule with status `pending`, from typed fields plus the originating sentence; never replaces a rule | built |
| `preview_rules` | The impact report of RU-9 for one rule, as if accepted (or switched on or off), with nothing simulated | built |
| `open_workbench` | Start the window and open it; return the port, or the install command if the extra is missing | M3 |
| `run_workbench` | Start a run on the active rules; returns a run id | M2 |
| `get_run` | A run's record and results | M2 |
| `compare_runs` | The comparison of RN-4 | M2 |
| `get_patient_calls` | One patient's provenance, gene and node level (PR-1) | M2 |

`open_workspace` is the minimal part of the workspace (RN-1) that the rules tools
need; it saves the data paths once so that a preview does not repeat them.
`preview_rules` previews one rule at a time: a pending rule as if the user had
accepted it, any rule as if switched on or off.

**Accepting is not a tool.** Until the workbench has a window, the user accepts
with `mcp-profile-server accept --workspace DIR RULE_ID...`, which shows each
rule with the sentence it came from and asks. It is a command, so the agent has
no tool for it (WB-5). The tool does not declare `author`, `status` or `enabled`;
the server drops undeclared arguments, so passing them has no effect, and a
proposal is always stored as agent-authored, pending and on. The tools preview
only: nothing yet builds a profile from the rules or lets `run_cohort` use them.

Every run the agent starts is recorded as agent-started. The surface works with
any MCP client, including ones that cannot display interactive UIs.

## Decisions

Numbered as settled with the user on 2026-12-21. The draft's open questions
OQ-1 to OQ-14 are all answered below or dropped with their BRAF framing.

1. **Generality.** **Decided:** generic. Any MaBoSS model, any cohort, patients
   not cell lines. The BRAF framing of the draft is dropped; it survives only as
   the motivation recorded in Background. (Draft OQ-1, OQ-9.)
2. **Placement.** **Decided:** inside the PROFILE server, calling its services
   as Python. Not a sixth server and not over MCP, which would duplicate
   session, profile and cohort state. (Draft OQ-4.)
3. **Window.** **Decided:** a local web page from the same process. Jupyter is
   dropped: a notebook runs in its own process and cannot share a live session
   as WB-4 requires. The draft's M1 and M5 go with it.
4. **Naming.** **Decided:** *interpretation rule* for mutation → call,
   *logical rule* for the model's own logic, *call* for the 0/1 value,
   *workbench* for the window, *workspace* for its folder.
5. **Tier 1 source.** **Decided:** OncoKB, for mutations and copy number alike.
   OncoKB annotates genes rather than models, so it is the one curated base that
   stays generic. General entries are matched as well as exact changes (RU-4).
   Tier 1 comes from a table or the
   OncoKB API, and falls through to Tier 2 when neither is available (RU-5). The earlier proposal to freeze a published
   authors' profile as the base is rejected: it only works for a cohort that has
   one. (Draft OQ-3.)
6. **The faithful port.** **Decided:** `build_mutant_profile` is unchanged. Its
   two non-OncoKB steps ship as Tier 2 rules, off by default. (RU-7, PR-3.)
7. **Rule language.** **Decided:** plain language in, fields stored. No
   expression language, no user-supplied code, refusal over approximation.
   Reason: a saved run must replay from stored fields, never by re-interpreting
   a sentence with a model whose answer may differ. (RU-1 to RU-3.)
8. **Conflicts.** **Decided:** Tier 1 wins, Tier 2 fills blanks, 0 beats 1
   within Tier 2, not configurable. The draft's plain "0 wins" would let a
   user's rule silently overturn a curated call. Refined while building M1:
   Tier 1 wins per variant, not per gene, and a mutation value beats copy
   number (RU-6), to match the original. (Draft OQ-6.)
9. **Granularity.** **Decided:** rules only, no per-patient overrides, which
   would amount to tuning individual patients by hand. (Draft OQ-5.)
10. **Provenance at two levels.** **Decided:** gene calls and node calls are
    both shown, and the preview counts nodes left NA by disagreement. (Draft
    OQ-11 in part.)
11. **Readout.** **Decided:** the user picks the output nodes and one primary
    node; raw values always shown; the ratio undefined below a stated minimum.
    (Draft OQ-7.)
12. **Mutation data.** **Decided:** supplied by the user, checksummed per run.
    No release is pinned. Readers expect MAF and GISTIC column names; other
    formats need a column mapping. (Draft OQ-2.)
13. **Outcome data.** **Decided:** no hiding and no mandatory freeze. The
    draft's scheme assumed cell-line drug-response AUC; a clinical cohort has
    groups, which `compare_groups` already handles. Replaced by permanent
    exploratory marking (RN-6) and by RN-8. (Draft OQ-8.)
14. **Noise threshold.** **Decided:** measured from repeated seeds, provisional
    until then. The draft's 0.014 is not adopted.
15. **Runtime.** **Decided:** designed as a background job regardless, since the
    session already allows one at a time. Actual cohort runtime is to be
    measured, not assumed. (Draft OQ-10.)
16. **Packaging.** **Decided:** one package, optional `workbench` extra, window
    opened on demand, state in a local workspace folder, single user, local
    only. No Docker and no hosted service in V1. (Draft OQ-12, OQ-13, OQ-14.)
17. **Agent boundary.** **Decided:** propose-only, acceptance in the window
    behind a per-launch token, no `accept_rule` tool, external file edits load
    as pending. Recorded as a guard against accidents, not a security boundary.
18. **Build order.** **Decided:** engine and tests first, window second. There
    is no point painting a graph before the calls behind it are provably right.
19. **Validation cohort.** **Decided (amended 2026-12-22):** parity is proven on
    the Fumia2013 fixtures in `tests/data/profile/omics`, whose expected
    profiles were produced by the original's own R code. The prostate cohort
    in `test_data/` has no OncoKB or driver tables, so it serves only as a
    smoke test of Tier 2 on real mutations. The BRAF data is not in this
    repository and is not a dependency.

## Acceptance criteria

- **AC-1:** with the ready-made Tier 2 rules switched on, `exact` OncoKB
  matching and the same tables, the engine reproduces the original's own R
  output for mutations, for copy number, and for both, on the Fumia2013
  fixtures. Every ready-made rule must be needed: dropping one breaks it.
  (Met by `tests/test_profile_interpret.py`.)
- **AC-2:** with Tier 1 only, every call traces to an OncoKB entry, and the
  exact/general split is reported.
- **AC-3:** switching a rule and rerunning changes only the patients the
  preview listed, including the nodes it said would stay NA.
- **AC-4:** any recorded run replays from its record, reproducing its results
  within the measured noise.
- **AC-5:** a rule the agent proposes has no effect until the user accepts it in
  the workbench.
- **AC-6:** every node call shown carries its genes, variants, rules and tier,
  or a stated reason for being NA or unreachable.

## Milestones

1. **M1 Engine.** Rules engine, `rules.yaml`, Tier 1 with general OncoKB
   entries, the ready-made Tier 2 rules, provenance, preview. Tests to AC-1,
   AC-2, AC-3. No UI.
2. **M2 Workspace.** Workspace folder, run records, replay, comparison, the
   measured noise threshold. Tests to AC-4.
3. **M3 Workbench.** Graph, provenance panel, rule editor, results, cohort
   table.
4. **M4 Agent.** The MCP tools of section 8, pending proposals, shared state,
   the acceptance token. Tests to AC-5, AC-6.

## Out of scope

- Editing the model's logic: nodes, edges and logical rules stay in MaBoSS
  (spec 00).
- Fitting model parameters to outcome data.
- Protein (RPPA) profiles, and merging mutation with RNA calls (spec 11).
- Per-patient manual overrides, editable RNA settings, configurable conflict
  policy.
- Multiple users, authentication, remote or hosted deployment.
- Downloading driver, mutation or expression data: all are supplied by the
  user. OncoKB is the one exception, queried through its API for distinct
  variants only (RU-5).

## Prerequisites

- Release 2.7.0: the PROFILE plugin works only once it is on PyPI. Upstream
  released 2.6.0 without PROFILE, and PyPI does not reuse version numbers.
  This spec's work follows it.
- An OncoKB annotated-variants table or API token for a real Tier 1. Whether
  either is at hand is unresolved; RU-5 keeps M1 testable without them.
