# 06 — Treatment screening

Status: Accepted (2026-12-09)

## Purpose

Defines how the server simulates candidate treatments on patient-specific
models and ranks them by their effect on chosen outputs. This answers
questions like: "for this patient, or this group of patients, which
inhibitions most increase Apoptosis or decrease Proliferation?"

## Background

- The original PROFILE repository (reference commit `87db279`) has **no
  treatment-screening code**. Its simulation script only personalizes and
  simulates.
- Béal et al. 2021 (BRAF treatments in melanoma and colorectal cancer) and
  Montagud et al. 2022 (prostate cancer, the Montagud2021 model in this
  repo's `models/`) simulate drugs on personalized models. They use **full
  inhibitions** (node locked OFF) and **partial inhibitions** of different
  strengths, and they compare the effect on phenotype nodes across patients
  or cell lines. The exact way partial inhibition was encoded in those papers
  must be checked against their code and supplementary material before this
  spec is accepted (see decision 2).
- In this suite, `MaBoSS/server.py::simulate_mutation` runs a mutated copy of
  a model (ON/OFF/WT) and keeps the run separate from ordinary runs.

## Proposal

### A treatment

A named set of node perturbations, for example:

```
{"name": "PI3Ki+AKTi",
 "perturbations": [{"node": "PI3K", "effect": "inhibit", "strength": 1.0},
                   {"node": "AKT",  "effect": "inhibit", "strength": 0.5}]}
```

- `effect`: `inhibit` or `activate`.
- `strength`: 1.0 means full; the node is locked OFF for `inhibit` and ON for
  `activate`. **V1 accepts only 1.0** (decision 2); partial effects are a
  later extension.
- A treatment is applied **after** personalization. It overrides the
  patient's profile on the perturbed nodes; this is the order the papers use.

### A screen

- **Targets**: one patient, a list of patients, or a whole cohort run (which
  reuses its personalization and settings).
- **Treatments**: an explicit list, or a generated set, either single
  perturbations over a list of candidate nodes, or all pairs of them.
- **Objective**: one or more outputs with a direction, e.g.
  `Apoptosis: increase` and `Proliferation: decrease`.
- **Result** per (patient, treatment): the final output values, the delta
  against the untreated patient model, and an objective score (mean of the
  signed deltas over the chosen outputs).
- **Ranking**: per patient, and across the cohort (mean score, and the
  fraction of patients who improve).

### Limits

The number of simulations is patients × treatments, and pairs grow
quadratically. The cost guard of spec 04 applies to the total. Generated pairs
are limited to 20 candidate nodes (190 pairs) by default.

### Interpretation guard

Results are model predictions. Every result text says so, in the same
spirit as the MaBoSS server's note that a run does not establish biological
validity.

## Implementation notes

Points the spec left open, settled while implementing (added 2026-12-09).

- **Tools.** Five, as spec 07 decision 2 asks for background work: `screen_treatments`,
  `get_screen_status`, `cancel_screen`, `resume_screen` and `get_screen_results`; the last four take an
  optional `screen_id` (default: the session's most recent screen).
- **Request shape.** `objective` is a list of `{output, direction}` (1 to 10 outputs, which are also the
  outputs simulated). *Targets* are either `profiles` (with `rate_factor`, `reset_inputs_to`, and `patients`
  or `first_n`) or `cohort_run_id`, which reuses that run's profiles, `rate_factor`, `reset_inputs_to`,
  patients and simulation settings (the first three cannot then be given; `patients` / `first_n` may narrow
  the run's patients and a setting may be overridden). *Treatments* are either `treatments`
  (`{name?, perturbations: [{node, effect, strength}]}`, a missing name becoming
  `inhibit PI3K + inhibit AKT`) or `candidate_nodes` with `mode` `single` | `pairs` and one `effect`.
  Limits: at most 500 treatments, 1 to 5 nodes per treatment, unique names, no two treatments with the
  same perturbations; pairs from 2 to 20 nodes (singles are bounded by the 500 only).
- **How a node is locked.** With pyMaBoSS `mutate` (`OFF` for `inhibit`, `ON` for `activate`), the encoding
  of the MaBoSS server's `simulate_mutation`, plus the node's initial state set to the locked value (left
  alone if declared jointly with other nodes). Unlike the `mutants` personalization method it needs no
  `$u_X`/`$d_X` parameters, so any node can be treated, and it overrides the rates a profile set. The
  generic model is never touched: `apply_changes` now gives each personalized copy its own `mutations` and
  `mutationTypes` (they were shared with the generic model, and `mutate` appends to them).
- **Execution.** Same background machinery as a cohort run (`services/runs.py`): a journal of one record per
  simulation, a manifest, a pool of `min(4, cpu_count)` workers, cancel, and resume checked by hash. Phase 1
  simulates every patient's *untreated* personalized model (the baseline, with the screen's own settings
  and seed; the cohort run's results are not read, so the screen stands alone); phase 2 simulates every
  treatment for the patients that have a baseline, patient by patient. The screen is `failed` if no
  baseline succeeds; a patient whose baseline failed has its treatments `blocked` (not simulated) until
  `resume_screen` retries the baseline. States are those of a cohort run. A session works on **one
  background job at a time**: a cohort run and a screen exclude each other; `clean_generated_files` is
  refused and `delete_session` cancels while one is active.
- **Cost.** Simulations = patients x (treatments + 1), against the cohort cost guard (decision 5 of spec 04).
- **Files.** `screen_<id>_manifest.json` and `screen_<id>_results.jsonl` (spec 04's rules: atomic manifest,
  fsynced append-only journal, last record of a pair wins, a line cut by a crash is ignored). No trajectories,
  and no separate export tool: the journal holds every result.
- **Results.** Read from the journal on demand, so they are the same during, after and after a cancel of a
  screen. `get_screen_results` has two views, `cohort` (the default) and `patient` (with `patient_id`), paged
  by `offset` / `limit` (at most 100). The score of a pair is the mean over the objective of
  `sign x (treated - untreated)`, the sign being +1 for `increase` and -1 for `decrease`, so higher is
  better. The cohort ranking sorts treatments by mean score over the patients whose baseline and treated
  simulation both succeeded (`n`), and gives the median, the fraction of those patients improved and the
  mean change and mean final value per output; failed, pending and blocked pairs enter nothing and are
  counted. The patient ranking lists every treatment, unranked ones last.
- **`min_effect` and the noise floor** (not in the spec; the default keeps its meaning). A patient is
  "improved" when its score is above `min_effect`, a read-time parameter of `get_screen_results` (default 0).
  Results come from sampled simulations, so a score is rarely exactly 0: every result also reports
  `noise_floor = sqrt(2 / sample_count)`, about two standard errors of the difference of two independent
  probabilities (worst case). It is conservative, since the simulations share a seed (a check on the mini test
  model with a treatment of a node nothing depends on gave scores below 0.012 where the floor is 0.10, and
  still marked 20% of patients as improved at `min_effect` 0).
- **Interpretation guard.** The start and result texts say the results are model predictions.
- **Not done here.** Exporting a treated patient model is spec 08 (`export_patient_model(treatment=...)`).
  Partial effects stay out (decision 2).

## Decisions

1. **Treatment screening in V1.** **Decided (2026-12-09, spec 00 decision 2):** yes,
   as a separate stage after personalization and cohort simulation.
2. **Partial inhibition.** **Decided (2026-12-09):** full inhibition and activation
   only in V1 (`strength` must be 1.0). The encoding of partial effects is
   revisited after checking Béal 2021 and Montagud 2022.
3. **Objective score.** **Decided (2026-12-09):** mean of the signed deltas over the
   chosen outputs.
4. **Pair screens.** **Decided (2026-12-09):** all pairs from at most 20 candidate
   nodes (190 pairs).

## Out of scope

Drug–target databases (mapping drug names to nodes): the agent supplies the
node names. Dose–response curves and pharmacokinetics.
