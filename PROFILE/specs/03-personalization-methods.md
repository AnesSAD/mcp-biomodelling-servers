# 03 — Personalization methods

Status: Accepted (2026-12-09)

## Purpose

Defines exactly how a patient's profile values change the generic model. This
is the scientific core of the server, so the default behaviour must match the
original PROFILE script.

## Background

All references below are to `Scripts/Simulations/MaBoSS_specific.py` at
reference commit `87db279`. The original works on a copy of the `.bnd`/`.cfg`
for each patient and edits the `.cfg` text with `sed`.

### Preparation of the generic model (applies to every patient)

Unless `-cfg/--CFGbypass` is given:

- **Outputs** (lines ~258–266): every node gets `is_internal = TRUE`, except
  the chosen outputs, which get `is_internal = FALSE`.
- **Inputs and constants** (lines ~268–272): every input node (rule
  `logic = X;`) gets `istate = 0.5`, or the value given with `-i`. Every
  constant node gets its constant value as istate. **This overrides the
  initial states written in the model's `.cfg`.**

### The four methods

Let `v` be the patient's value for node `X`. NA values are skipped.

| Method | CLI flag | Effect on node `X` | Lines |
|---|---|---|---|
| `init_cond` | `-c` | `[X].istate = v[1], (1−v)[0]`, with v rounded to 5 decimals | ~293–300 |
| `rates_basic` | `-rb` | `$u_X ← $u_X · f^(2v−1)` ; `$d_X ← $d_X / f^(2v−1)` ; **and** `[X].istate = v` | ~302–316 |
| `rates_advanced` | `-ra` | For each node `T` with activators `A₁…Aₙ` that have values in the profile: `$u_T ← $u_T · f^(2·mean(v_A)−1)`. For each node `T` with inhibitors `I₁…Iₘ`: `$d_T ← $d_T · f^(2·mean(v_I)−1)`. Input nodes present in the profile also get `istate = v` | ~318–340 |
| `mutants` | `-m` | `v = 0` → `$u_X = 0` and `istate = 0` (node locked OFF). `v = 1` → `$d_X = 0` and `istate = 1` (node locked ON) | ~342–352 |

`f` is the rate factor (`-rf`). The papers use values such as 100, so that
rates range from 1/f to f. A value of `v = 0.5` leaves the rates unchanged.

Notes on the original:
- `rates_advanced` uses the activators and inhibitors from the `.reggraph`
  file (spec 01). It changes the rates of the **target** node based on the
  values of its **regulators**, which include the node itself when the file
  lists a self-regulation such as `X -> X` (corrected 2026-12-10).
- **Combination order** for one patient (fixed by the code layout):
  `init_cond` → `rates_basic` → `rates_advanced` → `mutants`. Later methods
  overwrite earlier ones, so a mutant always wins over an initial condition.
- The original edits text with `sed` patterns such as
  `s/u_X *= *[0-9]*\.*[0-9]*;/…/g`. This is fragile: it depends on number
  formatting, and a node name that is a prefix of another can match too.

### Existing support in this suite

- pyMaBoSS `Simulation.mutate(node, "ON"|"OFF")` implements locked nodes
  (used by `MaBoSS/server.py::simulate_mutation`). It works through dedicated
  mutation parameters rather than by setting `$u_X = 0`. This needs a parity
  check (spec 10).
- `MaBoSS/services/model.py::edit_rates` already edits named rate
  coefficients without breaking conditional logic.
- pyMaBoSS sets initial states through `network.set_istate`.

## Proposal

1. Implement all four methods on an in-memory copy of the generic model with
   the pyMaBoSS API. No text edits.
2. Keep the original semantics and order, with one deliberate exception: the
   `.cfg` initial states of input nodes are kept unless `reset_inputs_to` is
   given (decision 1). Each method is a pure
   function: (generic model, patient values, parameters) → (patient model,
   list of changes).
3. **Preview**: for one patient, return every change as
   `node, parameter, before, after, method`. This lets the agent and the user
   check a personalization before running the cohort.
4. **Generic-model preparation** (outputs, input istates) is explicit and
   reported. It is not silently applied (see decision 1).
5. Nodes without `$u_X`/`$d_X` parameters: `init_cond` applies;
   `rates_*` and `mutants` skip the node and report it.
6. `rates_basic` and `rates_advanced` require an explicit `rate_factor`
   (f > 1). There is no silent default.

## Implementation notes

Points the spec left open, settled while implementing. Original semantics were
checked against `MaBoSS_specific.py` at the reference commit, and the personalized
parameters and initial states are compared with a re-implementation of the original
text edits on the Montagud model (`tests/test_profile_personalize.py`).

- **Two steps.** `personalize` returns the list of changes; `apply_changes` replays
  it on a copy of the generic simulation. A preview and a simulation therefore
  use the same list. The generic simulation is never modified.
- **Sequential reads.** As in the original, each method reads the current value of
  a parameter or initial state, so `rates_advanced` multiplies what `rates_basic`
  left, and a preview's `before` is the value at that step.
- **Exact arithmetic of the original.** `rates_basic`: up factor `round(f^(2v-1), 5)`,
  down factor `round(1/up, 5)` (not an independent rounding), then each is
  multiplied by the current rate. `rates_advanced`: `round(f^(2·nanmean-1), 5)`;
  the inhibitor factor scales `$d_T` directly. Initial state `p = round(v, 5)`,
  `P(0) = 1 - p`.
- **Which regulators count in `rates_advanced`:** those that are columns of the
  profile, with a value for this patient; the mean skips missing values. Dual
  regulators are in both groups.
- **Preparation is limited to initial states.** `reset_inputs_to` sets input nodes
  to that probability **and constant nodes to their value** (the original does
  both); without it neither is touched. Output nodes (`is_internal`) are applied at
  cohort-run time (spec 04), not by personalization.
- **Skipped nodes** (spec 03 proposal 5, extended): a node is skipped, whole, for a
  method when it has no `$u_`/`$d_` parameters, when its rate expression does not
  contain `$u_X` (up) or `$d_X` (down) so that changing the parameter would do
  nothing, when the parameter is not a plain number, or when its initial state is
  declared jointly (`[X, B].istate`): editing one member would silently drop the
  group, so it is not edited. The original crashes or silently does nothing in these cases.
- **Missing values** are skipped. The original writes `nan` initial states for a
  missing input value in `rates_advanced`; that is not reproduced.
- **`rate_factor`** must be finite, greater than 1, and small enough that `round(1/f, 5)`
  is not 0 (about 200,000): the original divides by zero there.
- **One profile per kind**, as in the original (one file per method flag). The
  patient must be in every profile used.
- **`mutants` locks** use `$u_X = 0` / `$d_X = 0` (decision 2), not pyMaBoSS
  `mutate`; the parity check with `mutate` is part of spec 10.
- **Parity checked (2026-12-10)** against the original script itself on Fumia2013:
  parameters and initial states are equal for all four methods, and locking at 0
  agrees with pyMaBoSS `mutate` in simulation (`docs/profile-parity.md`).

## Decisions

1. **Input-node initial states.** **Decided (2026-12-09):** keep the `.cfg` values by
   default. An explicit `reset_inputs_to` option (e.g. 0.5) reproduces the
   original behaviour, and parity tests (spec 10) use it.
2. **Implementation of `mutants`.** **Decided (2026-12-09):** exactly as the
   original: `$u_X = 0` or `$d_X = 0`, plus the initial state.
3. **Dual regulators in `rates_advanced`.** **Decided (2026-12-09):** counted as both
   activator and inhibitor, and reported.
4. **Combination order.** **Decided (2026-12-09):** fixed original order:
   init_cond → rates_basic → rates_advanced → mutants.
5. **`rates_basic` also sets the initial state.** **Decided (2026-12-09):** yes, as in
   the original.
6. **Rounding.** **Decided (2026-12-09):** values are rounded to 5 decimals, as in the
   original.

## Out of scope

Treatments (spec 06) reuse these mechanisms but are specified separately.
Editing logical rules.
