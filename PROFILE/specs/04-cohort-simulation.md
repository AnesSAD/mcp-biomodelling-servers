# 04 — Cohort simulation

Status: Accepted (2026-12-09)

## Purpose

Defines how the server runs one simulation per patient (plus a WT reference),
how long it may take, and how failures and reproducibility are handled.

## Background

Original (`MaBoSS_specific.py`, reference commit `87db279`):

- **WT run.** With no profile, a single run of the generic model is labelled
  `WT`. With profiles, there is no WT run; the user runs it separately.
- **Patient runs.** One `multiprocessing.Process` per patient, with at most
  `-p` processes in parallel (lines ~280–365). Each one runs the MaBoSS
  binary through the Perl script `MBSS_FormatTable.pl`. It then keeps the last
  line of the probability trajectory table and uses an R script to compute
  the marginal probability of each output node.
- Each patient's result line is appended to a shared text file with
  `echo … >>`. The **order of lines is not deterministic**, and a failed
  patient leaves no line and no error record.
- **Seeds and settings.** Simulation settings come from the `.cfg`
  (`sample_count`, `max_time`, `time_tick`, `thread_count`). Every patient
  uses the same seed if one is set in the `.cfg`.
- **Cost.** Example: Fumia2013 with `sample_count = 1000` and `max_time = 20`,
  on ~1,900 METABRIC patients.

In this suite, the MaBoSS server runs each engine call in a child process
(`MaBoSS/services/engine.py`, `engine_worker.py`). It reports progress through
`ctx.report_progress` and records failures with a diagnostic
(`record_failure`). It also warns that simulating without restricted outputs
is exponentially expensive.

## Proposal

### Cohort run request

A run names:
- the profiles to combine (by name, from spec 02) and their parameters
  (`rate_factor`, …);
- the output nodes (required, at most 10 by default);
- an optional subset of patients (IDs, or the first N);
- optional overrides of `sample_count`, `max_time`, `time_tick`, and `seed`.
  Overrides apply to the WT run and to every patient alike.

### Execution

- **WT first.** A WT run with the same settings is always done first, so
  every cohort has its own reference.
- **Parallelism.** Patients run in a pool of child processes; each engine
  call is isolated, as in the MaBoSS server. The default pool size is
  `min(4, cpu_count)`, and it can be overridden up to `cpu_count`. Engine
  `thread_count` is forced to 1 inside a pool to avoid oversubscription.
- **Long runs.** The tool returns a `cohort_run_id` immediately and works in
  the background. A status tool reports `done / failed / total`, the elapsed
  time, and an estimate of the remaining time. The run can be cancelled.
- **Durability.** Each patient's result is written to the run's directory as
  soon as it is ready. A partially finished run can be resumed: only missing
  patients are simulated, with the same model revision, profiles, and
  settings, checked by hash.
- **Failures.** A failed patient gets a recorded error (message and engine
  diagnostic). It does not stop the cohort, and it is listed in the status and
  in the results.

### Reproducibility

- Every run stores a manifest with: model revision, profile hashes, profile
  kinds and parameters, outputs, settings, seed, engine versions, start and
  end times, and the patient list.
- The seed is fixed for the run (default: the `.cfg` seed, or 0 if absent)
  and is the same for every patient, so that differences between patients
  come from their profiles, not from random draws.
- Results are written in patient order, not completion order.

### Cost guard

Before starting, the server estimates the cost from patients ×
`sample_count` × `max_time / time_tick` × the number of nodes. It refuses runs
above a limit unless the agent passes `confirm_large_run=true`, and it gives
the estimate in the refusal.

## Implementation notes

Points the spec left open, settled while implementing.

- **Execution model.** A coordinator thread feeds a pool of worker threads; each worker
  personalizes one patient (spec 03) and calls `Simulation.run`, which the MaBoSS server's
  engine patch runs in a child process. Engine isolation is therefore the same as in the
  MaBoSS server (a crashing engine cannot take the server down) without a separate process
  pool. `thread_count` is forced to 1 and the pool defaults to `min(4, cpu_count)`.
- **Files.** The artifact manager is flat, so a run is three kinds of files in the session's
  artifact directory: `cohort_<id>_manifest.json` (rewritten atomically at each state change),
  `cohort_<id>_results.jsonl` (append-only journal, one record per finished simulation, flushed
  and fsynced; the last record of a patient wins, so a retry supersedes a failure; a line cut by
  a crash is ignored) and `cohort_<id>_trajectory_<index>.csv`. The journal is in completion
  order and each record carries its patient index; every table built from it (spec 05) is
  sorted by patient order.
- **Stored per simulation:** the marginal probability that each output is ON at the last time
  point, `th` (the TH column of the engine's table, as in the original export), the last time
  point, the duration, and how many changes and skipped values the personalization had.
  Trajectories (output marginals over time) are kept for WT always and for at most 20 patients
  named by the agent (decision 3). **The probability of each combination of outputs is not
  captured**: spec 05's optional state table needs either a flag at run time or a re-run.
- **States:** `running`, `completed` (even if some patients failed), `cancelled`, `failed`
  (the WT reference failed, so no patient was simulated). `cancel` stops starting new
  simulations; those in progress finish and are kept.
- **Resume** rebuilds the run from its journal, then checks the model revision and the profile
  hashes against what the run was started with, and simulates the patients that are missing or
  failed (and WT if it failed). It works on runs held by a live session. Sessions are not
  persisted, so a run cannot be resumed after the server restarts (the files stay on disk).
- **One active run per session**; a second `run_cohort` is refused until the first ends or is
  cancelled. Deleting a session cancels its run; `clean_generated_files` is refused while a run
  is active.
- **WT** is the generic model with no profile, simulated with the same settings, outputs and seed;
  when `reset_inputs_to` is given it gets the same input preparation as the patients.
- **Cost guard calibration (decision 5).** Cost = simulations x `sample_count` x
  (`max_time`/`time_tick`) x nodes, the simulations being the patients plus WT. On Fumia2013 at
  its own `.cfg` settings (98 nodes, `sample_count` 1000, `max_time` 20, `time_tick` 0.01) the
  bundled cmaboss engine took 0.63 s per patient (median of 4 personalized patients, one
  thread, Apple-silicon laptop): 100 patients cost 1.96e10 units and about 63 CPU-seconds, i.e.
  about 3.1e8 units per CPU-second. **The threshold is fixed at 2.0e10**; the refusal states
  the estimate in CPU-minutes, an order of magnitude that depends on the machine. For
  reference, the Montagud model at its own settings (133 nodes, `sample_count` 5000, `max_time`
  50, `time_tick` 0.1) crosses the threshold at about 60 simulations.
- **Request shape.** `settings` is flattened into `sample_count`, `max_time`, `time_tick`,
  `seed` and `workers`. `patients` and `first_n` are exclusive. `keep_trajectories` is added.
  The run ID is optional in the status, cancel and resume tools (the session's most recent run).

## Decisions

1. **Background execution model.** **Decided (2026-12-09):** the start tool returns
   at once with a run ID; separate status, cancel, resume, and result tools.
2. **Output nodes.** **Decided (2026-12-09):** required, at most 10 per run.
3. **Stored data.** **Decided (2026-12-09):** final marginal probabilities for every
   patient; full trajectories only for a subset of patients chosen by the
   agent.
4. **Seed policy.** **Decided (2026-12-09):** the same seed for every patient (and
   the WT run).
5. **Cost limit.** **Decided (2026-12-09):** a threshold is calibrated during
   development on Fumia2013 × 100 patients, then fixed in this spec. Above it,
   a run needs `confirm_large_run=true`.

## Out of scope

How results are presented and compared (spec 05). Treatments (spec 06).
