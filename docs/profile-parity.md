# PROFILE parity with the original

Date: 2026-12-10. The PROFILE server personalizes Fumia2013 exactly as the
original [sysbio-curie/PROFILE](https://github.com/sysbio-curie/PROFILE) script
does at commit `87db279`: every rate parameter and initial state is equal in all
7 cases, and every simulated probability agrees within sampling error. The result
files published in that repository do **not** match, because they were produced
in 2018 by an older script.

## Setup

- **Model:** Fumia2013 (98 nodes; `sample_count` 1000, seed 100) with its
  `.reggraph`.
- **Patients:** the first 20 of the METABRIC mutation and RNA profiles.
- **Outputs:** the original's 8 default outputs; rate factor 100.
- **Original side:** the unmodified `MaBoSS_specific.py` and its Linux MaBoSS
  binary, in a `linux/amd64` Debian container without network access.
- **Our side:** the server's personalization and cohort code, `maboss` 0.8.17 with
  `cmaboss` 1.0.0b34.
- **Matching the original's habits:** it always starts input nodes at 0.5, so we
  pass `reset_inputs_to=0.5`; its `rates_advanced` reads the `.reggraph`, so we
  load the model with it.

To reproduce, from the repository root with the project environment (the first
command needs Docker and network access, and takes about two and a half hours on
an Apple-silicon Mac; the second takes about 20 minutes):

```bash
python scripts/profile_parity/generate_reference.py WORKDIR
python scripts/profile_parity/compare.py WORKDIR
```

## Personalized models

Compared with the original's edited `.cfg` file of each patient.

| Case | Parameters changed (20 patients) | Patients with any difference |
|---|---:|---:|
| WT | 0 | 0 |
| `mutants` | 92 | 0 |
| `init_cond` (initial states only) | 0 | 0 |
| `rates_basic` | 2920 | 0 |
| `rates_advanced` | 2040 | 0 |
| `mutants` + `rates_basic` | 2924 | 0 |
| All four methods | 3364 | 0 |

## Simulated probabilities

1000 samples on both sides, 168 values per case (WT and 20 patients, 8 outputs).
A value counts as different when the gap exceeds
`4 * sqrt(p(1-p) * (1/n_ours + 1/n_original)) + 0.005`, with `p` the mean of the
two; the constant covers the original's 3-decimal printing.

| Case | Largest gap | Mean gap | Beyond tolerance | Patient values that differ from WT (of 160) |
|---|---:|---:|---:|---:|
| `mutants` | 0.029 | 0.004 | 0 | 54 |
| `init_cond` | 0.026 | 0.005 | 0 | 17 |
| `rates_basic` | 0.048 | 0.009 | 0 | 96 |
| `rates_advanced` | 0.042 | 0.008 | 0 | 53 |
| `mutants` + `rates_basic` | 0.065 | 0.008 | 0 | 99 |
| All four methods | 0.059 | 0.008 | 0 | 112 |

The last column shows that the comparison is not trivially satisfied: the
patients' outputs do move away from the generic model.

## What the study changed

The server did not count a node as its own regulator (`E2F -> E2F`, or an input
`X = X`). The original does, so `rates_advanced` gave different parameters for
all 20 patients. The server now does too.

Only the exact comparison caught this: with the old code, no simulated value was
beyond tolerance.

## The published result files

`Results/Simulations/resultsN_*_2.txt` and `_5.txt` (`mutants` + `rates_basic`)
differ from what the original script gives today. On the same 20 patients, 200
values per file:

| Compared with the published file | Mean gap | Beyond tolerance |
|---|---:|---:|
| Script at `87db279`, list 2 / list 5 | 0.125 / 0.067 | 42 / 24 |
| 2018 script, list 2 / list 5 | 0.024 / 0.019 | 15 / 10 |

The files date from 2018-02-28. The script of that time has a typo in the line
that locks an activating mutation: the `sed` pattern contains `= *=`, which never
matches, so nodes with value 1 were not locked ON. It was fixed upstream on
2020-01-27 (commit `f38a0a2`, "Correct typo mutants"). The model, profiles and
MaBoSS binaries are unchanged since 2018.

The typo accounts for most of the gap, **not all of it**. Eight of the 20
patients still have values beyond tolerance with the 2018 script, and we have not
found why.

The 2018 run used the three files of `Scripts/Simulations/` at commit `cc26c49`
(`MaBoSS_specific_Linux.py`, `MBSS_FormatTable.pl`,
`extract_output_probas.R`), with line endings converted to LF and tabs expanded
to 4 columns so that they run under Python 3 on Linux. It is not scripted here.

### Whole cohort

All 1866 patients, our `mutants` + `rates_basic` against the published files:
mean gap 0.097 (list 2) and 0.096 (list 5), with 3802 and 4276 of 18660 values
beyond tolerance. The original script was not rerun on the whole cohort, so
attributing these gaps to the typo rests on the 20 patients above.

Anyone comparing with published PROFILE figures should expect these differences:

| Output | Pearson | Spearman | Largest gap |
|---|---:|---:|---:|
| Apoptosis | 0.76 | 0.68 | 0.89 |
| Proliferation | 0.56 | 0.61 | 1.00 |
| ERK1_2 | 0.70 | 0.64 | 0.77 |
| CyclinE | 0.43 | 0.72 | 1.00 |
| CyclinD | 0.22 | 0.62 | 1.00 |
| ATM_ATR | 0.95 | 0.77 | 0.50 |
| PHDs | 0.96 | 0.96 | 0.50 |
| mTOR | 0.91 | 0.95 | 0.83 |
| FADD | 0.62 | 0.64 | 0.99 |
| MYC | 0.74 | 0.62 | 0.88 |
| Slug | 0.80 | 0.76 | 1.00 |
| RAGS | 0.46 | 0.75 | 0.89 |
| Rheb | 0.90 | 0.90 | 0.98 |
| eEF2 | 0.90 | 0.84 | 0.99 |
| RTK | 0.27 | 0.24 | 0.52 |
| PKC | 0.48 | 0.47 | 0.84 |
| NF1 | 0.69 | 0.66 | 0.98 |
| TCF | 0.78 | 0.92 | 1.00 |
| Miz_1 | 0.96 | 0.94 | 0.97 |
| ROS | 0.95 | 0.96 | 1.00 |

## Without the `.reggraph`

For Fumia2013, the regulatory graph the server derives from the logic has the
same activators and inhibitors for every node as the `.reggraph`.
`rates_advanced` therefore gives the same result without the file. This was
checked on this model only.

## Original behaviour deliberately not reproduced

- Input and constant nodes keep their `.cfg` initial state unless
  `reset_inputs_to` is given.
- A missing profile value is skipped. The original writes `nan` initial states
  for a missing input value in `rates_advanced`.
- A node that a method cannot edit safely (no `$u_`/`$d_` parameter, or a jointly
  declared initial state) is skipped and reported.
- A rate factor must be given, above 1, and small enough that `1/f` does not
  round to 0.
- Models are edited through pyMaBoSS, not by `sed` substitutions on the text.

## Kept as a test

`tests/test_profile_parity.py` runs without Docker, in about 20 seconds:

- the exact comparison for all cases and 20 patients;
- the simulation comparison for the 5 patients furthest from WT, at 500 samples;
- the exact comparison for a model received from the MaBoSS server;
- locking a node by setting its rate to 0 against a MaBoSS mutation.

Its data is described in
[tests/data/profile/README.md](../tests/data/profile/README.md).

## Mutant profiles from omics files

`build_mutant_profile` ports the mutation and copy-number code of the original
notebooks (`Fumia_META_profiles.Rmd`, `Fumia_TCGA_profiles.Rmd`, commit
`87db279`). It was compared with that code, run unchanged in R in a container
without network, on the data the repository holds, with Fumia2013's gene
mapping and the original's OncoKB, driver and HGNC tables.

| Profile | Patients | Cells | Cells with a value | Differ from the original code | Differ from the published file |
|---|---:|---:|---:|---:|---:|
| TCGA mutations | 817 | 56373 | 891 | 0 | 0 |
| TCGA copy number | 816 | 62016 | 2420 | 0 | 0 |
| TCGA merged | 816 | 62016 | 3261 | 0 | 0 |
| METABRIC mutations | 2369 | 40273 | 2513 | 0 | 0 |

Unlike the simulation results, the published profile files match today's code.

- **The symbol table matters.** The TCGA copy-number file lists the model gene
  `VEGFD` under its old name `FIGF`. Without `symbols_path` its calls are lost.
- **Not covered:** METABRIC copy number, because the external download the
  original points to no longer works. Protein profiles are not ported.
- **One extension,** without an original to compare with: `HGVSp_Short` is read
  when a file has no `MA:protein.change` column.

To reproduce (Docker and network access for the first command):

```bash
python scripts/profile_parity/generate_profile_reference.py WORKDIR
python scripts/profile_parity/compare_profiles.py WORKDIR
```

`tests/test_profile_omics.py` runs without Docker on invented inputs covering one
rule each, with expected tables produced by the original code.

## RNA profiles from an expression matrix

`build_rna_profile` ports the RNA code of the same notebooks (`compute_criteria`,
`normalize_exp`, `binarize_exp`). The original repository ships no tumour RNA
(its METABRIC and TCGA expression files are empty placeholders); its only real
RNA data is the TCGA normal-tissue matrix (113 samples, 20,440 genes). The
original functions were run unchanged on it in R 4.2.2 (mclust 6.0.0, diptest
0.76-0, moments 0.14.1), in a container without network, and compared gene by
gene with ours, with `log2(x + 1)` as in the TCGA notebook:

| Case | Genes | Category differs | Max \|difference\|, bimodality index | Normalized values (max \|difference\|) | Binary values differ |
|---|---:|---:|---:|---:|---:|
| The matrix, its own reference | 20,440 | 0 | 6e-13 | 2,155,328 (1e-14) | 0 of 171,753 |
| Odd samples against even samples as reference | 20,440 | 0 | 3e-13 | 1,078,448 (2e-14) | 0 of 91,413 |

The R categories were 17,122 unimodal, 1,964 zero-inflated, 1,196 discarded
and 158 bimodal genes (first case). The dip test, kurtosis and density peak
agree to 1e-13. Genes on several lines of a matrix (the original keeps them as
`SYMBOL-ENTREZ`) are left out of the profiles but count in the range threshold,
as in the original.

- **Mixture fitting matters.** `Mclust` starts univariate data from a split at
  the median (`qclass`), and after EM it replaces the parameters by one more
  M-step only when the proportions differ from the mean posteriors by more than
  √ε. Without that M-step, 2 of the 20,440 genes, whose bimodality index is
  within 0.001 of the 1.5 cut-off, changed category; with it on every gene, the
  categories agreed but the index still differed by up to 0.004 on slowly
  converging genes. Only the conditional step matches.
- **Statistics of discarded genes** are not computed (the original computes and
  then ignores them); this changes no value.

### Against the published METABRIC profiles

An extra check, with data that is not the original's: the public cBioPortal
matrix `brca_metabric/data_mrna_illumina_microarray.txt` (datahub commit
`86690e1`, 1,980 samples), restricted to the 1,904 patients of the published
`Fumia_META_RNA_norm.csv` and `Fumia_META_RNA.csv`. All 113 model genes are
unimodal. On the 60 nodes mapped to one gene, 57 have the same data as in 2018
(Spearman correlation of the raw values with the published values: 1.000): there,
the 108,528 normalized values agree to 6e-9 (the published file's rounding) and
the binary values are identical (6,228 of 6,228, no difference in which are
missing). The 3 others (`Caspase9`, `p21`, `VHL`) have other measurements today
(correlations 0.35, 0.32 and 0.003), and so do some genes of multi-gene nodes;
`FADD`, `IKK` and `eEF2K` have a value only in today's matrix. Reading the
689 MB matrix takes about 7 seconds.

To reproduce (Docker and network access for the first command; the METABRIC
matrix is downloaded separately, 689 MB):

```bash
python scripts/profile_parity/generate_profile_reference.py WORKDIR --rna-only
python scripts/profile_parity/compare_rna.py WORKDIR [--metabric data_mrna_illumina_microarray.txt]
```

`tests/test_profile_rna.py` runs without Docker on invented inputs (one gene
per rule), against tables produced by the original functions, to 1e-12.

## Limits

- One model. Zanudo, Cohen and Montagud2021 were not compared.
- 20 patients against the original script.
- Parity covers profile building from mutations, copy number and RNA,
  personalization and simulation. RNA parity uses normal tissue (the original's
  tumour RNA is not shipped) and a newer METABRIC release. Treatment screening has no counterpart in this
  comparison.
