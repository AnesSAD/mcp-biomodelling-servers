---
name: neko-maboss-profile-pipeline
description: End-to-end workflow to build a signalling network (NeKo), turn it into a Boolean model and simulate it (MaBoSS), then personalize it per patient from omics profiles and simulate the cohort (PROFILE). Use when the user wants a data-driven, patient-specific logical model from seed genes or from an existing model.
---

# NeKo → MaBoSS → PROFILE

Create one session per server and pass `session_id` explicitly. Move models
between servers with handoffs (`export_neko_handoff`, `import_neko_handoff`,
`export_maboss_profile_handoff`, `import_maboss_handoff`), not by copying files.
Confirm with the user before each step that changes the model.

## 1. Network (NeKo)
- Seeds in three tiers: inputs/receptors, central regulators, phenotype effectors.
  Missing inputs or feedback loops make pathways die out in simulation.
- Use a signed, directed resource. Run `preview_connection_impact` before any
  expensive connection strategy. Start with `max_len` 2–3; raise it only if seeds
  stay disconnected. `complete_connection` is O(N²) in node pairs.
- Keep only directed, signed interactions. Resolve conflicting signs from the
  cited references; drop unsigned binding.
- Check: no orphan or unregulated nodes, expected bridges between inputs and
  effectors exist, feedback loops have inputs.

## 2. Boolean model (MaBoSS)
- Activators combine with `|`, inhibitors with `& !`. Define phenotype readouts
  from effector nodes. Restrict output nodes to the smallest meaningful set.
- Initial probabilities use `[X].istate = p[1], (1-p)[0];`. `X.istate = p;`
  is read as deterministic 1.
- Baseline run: thousands of trajectories, `max_time` long enough to reach
  equilibrium, fixed seed.
- Check: baseline phenotype probabilities are plausible, not stuck at 0 or 1
  (usually missing inputs or a syntax error). Look for redundant rule terms
  such as `(A & B & !C) | (A & B)`, which silently disable `C`.

## 3. Personalization (PROFILE)
- Discrete omics (mutations, CNA): loss of function locks a node to 0, gain of
  function to 1. `build_mutant_profile` builds this profile from mutation and CNA files.
- Continuous omics (RNA): values must be normalized to [0, 1]; out-of-range
  values are rejected, never clipped. `build_rna_profile` normalizes from an
  expression matrix.
- Load each profile with `load_profile` and read its validation report (dropped
  columns, columns without effect, patient coverage) before going on.
- Use `preview_personalization` on one patient to review every change. Nothing
  is simulated at that point.
- To separate effects, also run "mutations only" and "RNA only" profiles.

## 4. Cohort simulation
- `run_cohort` with explicit output nodes (background job; follow with
  `get_cohort_status`), then `get_cohort_results`, `compare_groups`,
  `plot_cohort`, `export_cohort_results`.
- Report phenotype probabilities, shift from the wild-type baseline, and joint
  states (e.g. apoptosis and proliferation both active), which show
  heterogeneity.
- `screen_treatments` ranks interventions against an objective (e.g. apoptosis
  up, proliferation down).
- Results are model predictions, not clinical advice.

## Troubleshooting
| Symptom | Likely cause | Fix |
|---|---|---|
| Apoptosis near 1 at baseline | Missing input nodes | Add receptors/inputs and set them active |
| Knock-out has no effect | Redundant rule term | Simplify the rule so the node matters |
| All nodes start fully active | Wrong `istate` syntax | Use bracketed form |
| Profile rejected | Value outside [0, 1] | Normalize (rank or min-max) first |
| Proliferation decays to 0 | Feedback extinction in a small network | Add redundant pathways or inputs |
