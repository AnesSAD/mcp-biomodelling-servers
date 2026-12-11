# PROFILE MCP Server

PROFILE personalizes a generic MaBoSS Boolean model (one model shared by all
patients) with per-patient profiles, simulates one model per patient, compares
the patients, and screens treatments. It ports the simulation half of
[sysbio-curie/PROFILE](https://github.com/sysbio-curie/PROFILE) (Béal et al.,
*Front. Physiol.* 2019) to the Model Context Protocol (MCP).

Profiles are CSV files that you provide. A `mutants` profile can also be built
from mutation and copy-number files; the server does not process RNA or protein
data.

## Installation and startup

PROFILE ships in the
[`mcp-biomodelling-servers`](https://pypi.org/project/mcp-biomodelling-servers/)
package from version 2.6.0 and communicates over stdio:

```bash
python -m pip install mcp-biomodelling-servers
mcp-profile-server
```

or, in an isolated environment:

```bash
uvx --from mcp-biomodelling-servers mcp-profile-server
```

Simulations run on `cmaboss`, installed with pyMaBoSS. No `MaBoSS` executable, R
or Perl is needed. See the [repository README](../README.md) for supported Python
versions, plugins, client configuration and shared runtime behavior.

## What you need

- **A model**: MaBoSS `.bnd` and `.cfg` files. Mutant and rate profiles act on
  the `$u_X` and `$d_X` rate parameters of node `X`.
- **Profiles**: one CSV per kind, one row per patient (first column: patient ID),
  one column per model node. Gene-level columns can be mapped to nodes with a
  `namesToHugo` table.

| Profile kind | Values | Effect on node `X` |
|---|---|---|
| `mutants` | 0, 1, NA | locked OFF (0) or ON (1) |
| `init_cond` | 0 to 1, NA | initial probability of being ON |
| `rates_basic` | 0 to 1, NA | scales the up and down rates of `X`, sets its initial state |
| `rates_advanced` | 0 to 1, NA | scales the rates of the nodes that `X` regulates |

## From mutation and copy-number files

`build_mutant_profile` reads a mutation file (MAF) and/or a discrete copy-number
matrix, as distributed by cBioPortal, applies the rules of the original PROFILE
and loads the resulting `mutants` profile:

```
build_mutant_profile(name="genomic", mutations_path="data_mutations_extended.txt",
                     cna_path="data_CNA.txt", mapping_path="Fumia_namesToHugo_curated.txt",
                     oncokb_path="allAnnotatedVariants.txt", drivers_path="2020_pancancer.csv",
                     symbols_path="HUGO_Entrez.txt", sample_id_length=15)
```

The mapping, OncoKB, driver and symbol files above are those of the original
repository. OncoKB and the driver list are yours to supply, under their own
terms; without them only truncating mutations and copy-number changes get a
value. `sample_id_length=15` is for TCGA barcodes.

## From an RNA expression matrix

`build_rna_profile` classifies each gene of the model over the cohort (discarded,
bimodal, zero-inflated or unimodal, as the original PROFILE does), then loads a
normalized profile (values in [0, 1], `<name>_norm`) and a binary one (0, 1 or NA,
`<name>_bin`):

```
build_rna_profile(name="rna", expression_path="data_RNA_Seq_v2_expression_median.txt",
                  transform="log2p1", mapping_path="Fumia_namesToHugo_curated.txt",
                  symbols_path="HUGO_Entrez.txt")
```

Give the whole matrix: the classification threshold uses every gene. Use
`transform="log2p1"` for RNA-seq values (TCGA) and `"none"` for microarrays
(METABRIC). An optional `reference_path` (e.g. normal tissue) scores the patients
against the reference's distributions.

## From a model file to cohort results

The pipeline is: model file, MaBoSS, PROFILE.

1. **MaBoSS: load and check the generic model.**
   `build_simulation(bnd_path=..., cfg_path=...)`. For a `.bnet` file, call
   `bnet_to_bnd_and_cfg` first (see [Limits](#limits)).
2. **MaBoSS: hand it over.**
   `export_maboss_profile_handoff(biological_context=...)` writes a checksummed
   manifest.
3. **PROFILE: import it.** `create_session()`, then
   `import_maboss_handoff(manifest_path=...)`. To skip MaBoSS, call
   `load_model(bnd_path=..., cfg_path=...)` instead of steps 1 to 3.
4. **PROFILE: load profiles and preview one patient.**
   `load_profile(name, kind, csv_path=...)`, then
   `preview_personalization(patient_id, profiles=[...])`.
5. **PROFILE: run the cohort.** `run_cohort(profiles=[...], outputs=[...])`
   returns at once; poll `get_cohort_status`.
6. **PROFILE: read the results.** `get_cohort_results`, `compare_groups`,
   `plot_cohort`, `export_cohort_results`.

Rate-based profiles also need `rate_factor` (the papers use 100). If the servers
cannot read each other's files, move the handoff with `export_handoff_bundle`
and pass `handoff_bundle` instead of `manifest_path`.

## Tools

| Group | Tools |
|---|---|
| Sessions | `create_session`, `list_sessions`, `list_artifact_sessions`, `set_default_session`, `delete_session` |
| Model | `load_model`, `import_maboss_handoff`, `inspect_model` |
| Profiles | `load_profile`, `build_mutant_profile`, `build_rna_profile`, `list_profiles`, `inspect_profile`, `preview_personalization` |
| Cohort runs | `run_cohort`, `get_cohort_status`, `cancel_cohort_run`, `resume_cohort_run` |
| Results | `get_cohort_results`, `compare_groups`, `plot_cohort`, `export_cohort_results` |
| Treatments | `screen_treatments`, `get_screen_status`, `cancel_screen`, `resume_screen`, `get_screen_results` |
| Handoffs | `export_patient_model`, `export_handoff_bundle` |
| Files | `list_generated_files`, `clean_generated_files` |

Resources: `docs://profile/agent_manual`, `docs://profile/personalization_methods`,
and `profile://session/{session_id}/model`, `/profiles` and `/runs`. Prompt:
`profile_workflow_prompt`. The agent manual describes every rule and file format
in detail.

## Handoffs

- **MaBoSS to PROFILE**: the generic model (`export_maboss_profile_handoff`,
  then `import_maboss_handoff`).
- **PROFILE to MaBoSS**: one patient's model, to inspect or extend
  (`export_patient_model(format="maboss_handoff")`, then MaBoSS
  `import_profile_handoff`).
- **PROFILE to files**: `export_patient_model(format="bnd_cfg")` writes the
  model and a provenance record.

An exported patient model records the patient ID, the generic model revision,
the profile hashes and the applied changes, but no profile values. Pass
`pseudonymize=true` to replace the patient ID.

## Limits

- **`.bnet` models take initial states only.** The conversion gives constant
  rates with no `$u_X` or `$d_X` parameters, so `mutants`, `rates_basic` and
  `rates_advanced` values are skipped (and reported). Add the parameters to the
  `.bnd` and `.cfg` files to use those kinds. Treatments work on any node.
- Outputs are required for every run, from 1 to 10 nodes.
- A session holds one model and runs one cohort or screen at a time.
- No profile generation from RNA or protein data, and no survival analysis.
- Results are model predictions, not clinical evidence.

## Credits and license

The personalization methods follow `MaBoSS_specific.py` of the original PROFILE
(reference commit `87db279`), © 2018 Computational Systems Biology of Cancer at
Institut Curie, BSD 3-Clause: see [LICENSE-PROFILE](LICENSE-PROFILE). This
server is distributed under GPL-3.0-only.
