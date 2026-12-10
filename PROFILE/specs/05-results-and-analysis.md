# 05 — Results and analysis

Status: Accepted (2026-12-09)

## Purpose

Defines what a cohort run produces, how the agent reads it without flooding
its context, and which comparisons the server computes itself.

## Background

Original output (`Results/Simulations/results_<case>.txt`, reference commit
`87db279`): a tab-separated file with one line per patient:

```
n_profile  Patient_ID  Time  <output_1>  …  <output_k>  TH
```

- Each `<output_i>` value is the **marginal probability that the output node
  is ON** at the last time point. It is computed by
  `Scripts/Simulations/extract_output_probas.R` from the last line of the
  MaBoSS probability trajectory table. This is not the probability of each
  combination of outputs, which is what the MaBoSS server returns (e.g.
  `Apoptosis -- Proliferation`).
- `TH` is the entropy column of the trajectory table.
- Downstream analysis (`Scripts/Analysis/*.Rmd`) is in R. It compares these
  scores with clinical data: survival curves, subtype comparisons (PAM50 for
  breast cancer), and correlations.

In this suite, the MaBoSS server keeps durable run manifests
(`run_<id>.json`) through `mcp_biomodelling_servers/artifact_manager.py`, and
returns bounded tables (≤100 columns, ≤100 rows per call).

## Proposal

### Stored results (per cohort run)

- `cohort_results.csv`: one row per patient, plus the WT row first. Columns:
  `patient_id`, `status` (ok/failed), one column per output with its final
  marginal probability, and `delta_<output>` = patient − WT.
- `cohort_state_probabilities.csv` (optional): final probability of each
  combination of outputs, in the format of the MaBoSS server's result table.
- The run manifest (spec 04).
- Exports in the original PROFILE format (`n_profile Patient_ID Time …`), so
  that the original R analysis scripts can read them.

### Retrieval (bounded)

- **Summary** (default): number of patients, and per output the WT value,
  mean, median, standard deviation, min/max, and the 5 patients with the
  highest and lowest values.
- **Page**: rows `offset … offset+limit` (≤100), sortable by any output.
- **Single patient**: final values, and its trajectory if it was kept.

### Comparisons computed by the server

- **Patient vs WT**: the `delta` columns, as above.
- **Groups** (optional): if the agent provides a clinical CSV (`patient_id`
  plus a categorical column, e.g. PAM50 subtype or stage), the server reports
  per-group summaries of each output and a non-parametric test
  (Mann–Whitney for 2 groups, Kruskal–Wallis for more).
- **Plots**: distribution of each output across the cohort (histogram or
  violin plot, by group if given), and patients-by-outputs heatmap for ≤200
  patients. PNG files, like the MaBoSS server's plots.

## Implementation notes

Gaps in the spec that the implementation had to settle (added 2026-12-09):

- **Tools.** Four, all taking an optional `cohort_run_id` (default: the session's latest run):
  `get_cohort_results` (`view` = `summary` | `page` | `patient`), `compare_groups`,
  `plot_cohort` (`kind` = `distribution` | `heatmap`) and `export_cohort_results`
  (`format` = `csv` | `profile_txt`).
- **Read from the journal, not from a separate file.** `cohort_results.csv` is not written as the
  run goes: every view is built on demand from the run's journal (spec 04), so it is the same
  during, after and after a cancel of a run. Patients without a record are `pending`, failed ones
  keep their error; neither enters any statistic. The csv and the original-format file are
  produced by `export_cohort_results` (named `cohort_<id>_cohort_results.csv`,
  `cohort_<id>_profile_results.txt`) and are rewritten identically on repeat calls.
- **State probabilities need `keep_states=true`.** Spec 04 stored only the marginals. The
  optional table of the spec is available when `run_cohort(keep_states=true)` stored each
  simulation's state probabilities (`cohort_<id>_state_probabilities.csv`, WT first, `<nil>`
  column first, every other state seen). Off by default because it can hold 2^outputs states per
  patient.
- **`WT` is a reserved patient ID** (the csv and the heatmap show the reference as `WT`); `run_cohort`
  refuses a patient with that ID.
- **Original-format file.** `n_profile Patient_ID Time <outputs> TH`, tab-separated; WT is
  `n_profile` 0 and patients are numbered 1..N by position in the run (so a failed patient leaves a
  gap, and the numbers do not shift); failed and pending patients have no line, as in the original.
  `Time` is the last time point of the trajectory table (`max_time - time_tick`, e.g. 49.9 for
  `max_time` 50 and `time_tick` 0.1).
- **Bounds.** Pages: at most 100 rows. Summary: 5 highest and lowest patients per output. A kept
  trajectory is thinned to at most 100 evenly spaced points. Clinical CSV: at most 20,000 rows and
  20 groups (a continuous column is refused with advice to bin it). Heatmap: at most 200 patients,
  distribution plot: at most 8 groups.
- **Tests.** Mann-Whitney U (two-sided, scipy default method) for two groups, Kruskal-Wallis H for
  more. p-values are not adjusted for the number of outputs (a warning says so); groups below 5
  patients are flagged; identical values give "no test" rather than an error. Groups are taken in
  name order, so the U statistic is that of the alphabetically first group. `scipy` is a new
  dependency of the package.
- **Plots.** Fixed 0-1 probability axis, categorical palette in fixed order, WT as a labelled line
  (distribution) or top row (heatmap). Saved as `cohort_<id>_<kind>_<hash>.png` (the same picture
  is the same file) and returned inline.

## Decisions

1. **Main score.** **Decided (2026-12-09):** marginal probability of each output node,
   as in the original; output combinations are an optional extra table.
2. **Clinical comparison in V1.** **Decided (2026-12-09):** group summaries and
   non-parametric tests (Mann–Whitney, Kruskal–Wallis) only; no survival
   analysis.
3. **Plots in V1.** **Decided (2026-12-09):** distribution plots and a
   patients-by-outputs heatmap (≤200 patients).
4. **Original-format export.** **Decided (2026-12-09):** yes, for compatibility with
   the original R analyses.

## Out of scope

Treatment results (spec 06). Survival modelling beyond decision 2.
