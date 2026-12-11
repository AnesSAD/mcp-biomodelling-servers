# 11 — Profile generation (future)

Status: step 1 (mutations and CNA) implemented 2026-12-10; step 2 (RNA)
accepted 2026-12-11; proteins are future work.

## Purpose

Describes step 1 of the original pipeline, turning raw omics data into
profiles, so that we can later decide which parts to bring into the server.
V1 accepts profiles produced elsewhere (spec 02).

## Background

`Scripts/Profiles/Fumia_META_profiles.Rmd` (reference commit `87db279`;
similar files exist for TCGA, Zanudo, and Cohen/TCGA colon). R packages used:
tidyverse, mclust, diptest, moments, VennDiagram, networkD3 (and biomaRt in
`MB_profiles.Rmd`).

### Inputs

cBioPortal-style files under `Data/` (mutations in MAF format, discrete CNA,
RNA expression, RPPA proteins, clinical data). Also two annotation tables:
OncoKB variants (`Data/Common/allAnnotatedVariants.txt`) and oncogene/TSG
q-values from Tokheim et al. (`Data/Common/2020_pancancer.csv`). The original
repository ships only some of these; several data files are empty
placeholders because of their size or licensing.

### Mutations → binary (lines ~120–235)

- Truncating or inactivating mutations → 0.
- Any variant found in OncoKB → 1 if its effect mentions "Gain", 0 if "Loss",
  **even if it is truncating or silent** (corrected 2026-12-10).
- Other variants that are neither truncating nor silent, in a driver gene
  (Tokheim q ≤ 0.1), and **only if SIFT says deleterious or PolyPhen damaging**
  (corrected 2026-12-10): oncogene → 1, tumour suppressor → 0 (it wins).
- When a patient has both 0 and 1 for a gene, 0 is kept: inactivating
  mutations dominate.

### CNA → binary (line ~240)

Only the stringent GISTIC values are used: +2 → 1 (amplification), −2 → 0
(deep deletion). Other values → NA.

### RNA → binary and continuous (lines ~267–530)

The input is a cBioPortal expression matrix (genes x samples), read like the
copy-number file: genes renamed through the HUGO/Entrez table, duplicated
symbols kept under `SYMBOL-ENTREZ`. The TCGA notebook first applies
`log2(x + 1)` (RNA-seq); the METABRIC one does not (microarray).

- **Classification of each gene's distribution** (`compute_criteria`), on the
  non-missing values of the gene. With `threshold` = median over **all genes of
  the file** of their range (max − min), divided by 10, in this order:
  1. *Discarded*: range < `threshold`, or more than 95 % of the values are 0;
  2. *Bimodal*: BI > 1.5 and dip-test p < 0.05 and kurtosis − 3 < 1;
  3. *ZeroInf*: the peak of R's `density()` (default bandwidth `bw.nrd0`, 512
     points) is below `threshold`;
  4. *Unimodal*: the rest.

  BI is the Bimodality Index of Wang et al. 2009, `δ·√(π(1−π))`, from a
  two-component Gaussian mixture with equal variances (`Mclust`, model "E",
  G = 2); δ = |μ₂ − μ₁| / σ. The dip test is Hartigan's (`diptest::dip.test`,
  interpolated p-value). Kurtosis is `moments::kurtosis` (not bias-corrected).
- **Normalization to [0, 1]** (`normalize_exp`):
  - Bimodal: posterior probability of the higher-mean mixture component;
  - Unimodal: `1/(1 + e^(−λ(x − median)))`, `λ = log(3)/MAD` (R's `mad`,
    scaled by 1.4826);
  - ZeroInf: `(x − q01) / q99(x − q01)`, clipped to [0, 1], where q01 is the
    1 % quantile of the reference and q99 the 99 % quantile **of the patients'
    values** (not of the reference: kept as in the original);
  - Discarded: NA.
- **Binarization to 0/1/NA** (`binarize_exp`):
  - Bimodal: 0 at or below the largest value confidently (uncertainty ≤ 0.05)
    in the low component, 1 at or above the smallest value confidently in the
    high component, NA between;
  - Unimodal and ZeroInf: outlier tails, 1 above Q3 + IQR, 0 below Q1 − IQR,
    NA between;
  - Discarded: NA.
- **Reference cohort** (TCGA notebook, `RNAref`): categories, mixtures and
  thresholds are computed on a reference matrix (normal tissue), and the
  patients' values are scored with them. Without a reference, the cohort is its
  own reference.
- Quantiles are R's type 7.

### Merging (lines ~540–690)

Combined profiles: `mutCNA` (mutations, then CNA where mutations are NA),
`mutRNA`, … Then gene → node mapping, with the aggregation rules described in
spec 02.

## Possible future proposal

1. **Mutations and CNA first** (simple rules, few dependencies). A tool takes a
   MAF-like file and/or a discrete CNA matrix plus a mapping file, and returns
   a node-level binary profile. OncoKB and Tokheim tables are supplied by the
   user.
2. **RNA normalization and binarization next.** It needs Python equivalents of
   Mclust, the dip test, and kurtosis (scikit-learn GaussianMixture,
   `diptest`, scipy). Results must be compared with the R outputs on a shared
   dataset, with tolerance, because the fitting algorithms differ.
3. **Never** download protected-access data. Only process files that the user
   provides.

## Decisions (direction for future work)

1. **First part to port.** **Decided (2026-12-09):** mutations + CNA.
2. **R or Python.** **Decided (2026-12-09):** port to Python, so the server stays
   installable with `uvx` alone.
3. **Separate server or PROFILE tools.** **Decided (2026-12-10):** a tool in
   PROFILE.
4. **OncoKB and driver tables.** **Decided (2026-12-10):** optional, supplied by
   the user, never shipped; the report states what was left unassigned.
5. **Parity data.** **Decided (2026-12-10):** the original repository's TCGA and
   METABRIC files. Its external download site (Bitbucket) no longer works.
6. **Dip test.** **Decided (2026-12-11):** the PyPI `diptest` package (GPLv2+,
   compatible with the package's GPL-3.0; same interpolated p-value table as
   R's `diptest`). It has wheels for CPython 3.9 to 3.15 on macOS, Windows and
   Linux x86_64; Linux arm64 builds from source.
7. **Mixture model.** **Decided (2026-12-11):** our own numpy EM for two
   Gaussians with equal variances, as `Mclust` fits univariate data (read in
   mclust 6.0.0): start from the quantile partition of `qclass` (for two
   groups, a split at the median), EM to the relative log-likelihood tolerance
   1e-5, then one more M-step for the reported parameters only when the
   proportions differ from the mean posteriors by more than √ε
   (`summaryMclustBIC`); the posteriors (`mc$z`) stay those of the last E-step.
   Parity reached 1e-13 on the TCGA normal matrix (see `docs/profile-parity.md`).
8. **RNA parity data.** **Decided (2026-12-11):** the original repository ships
   no tumour RNA (`data_expression_EMPTY_.txt`,
   `data_RNA_Seq_v2_expression_median_EMTPY_.txt`); only the TCGA normal-tissue
   matrix is real. Parity is (a) the original R functions, unchanged, on that
   matrix, with and without a reference (two halves of the samples), and (b) as
   an extra check, the public cBioPortal METABRIC microarray matrix (open
   access) against the published `Fumia_META_RNA*.csv`, whose data version may
   differ from the one used in 2018.
9. **Mutations + RNA merge (`mutRNA`).** **Decided (2026-12-11):** not in step 2.

## Implementation notes (2026-12-10)

- `PROFILE/services/omics.py`, tool `build_mutant_profile`. Parity: identical to
  the original code and published files for TCGA mutations, CNA and merged
  profiles and METABRIC mutations (`docs/profile-parity.md`).
- The original renames copy-number genes through a HUGO/Entrez table. This
  matters (`FIGF` → `VEGFD` in Fumia), hence the optional `symbols_path`.
- Extension: `HGVSp_Short` is accepted when `MA:protein.change` is absent.

## Step 2 design (2026-12-11)

- Tool `build_rna_profile` in PROFILE, code in `PROFILE/services/rna.py`
  (reading, classification, profiles) and `PROFILE/services/rna_stats.py`
  (mixture, density peak, quantiles). Inputs: an expression matrix, `transform`
  (`none` or `log2p1`, applied to both matrices), an optional reference matrix,
  the gene-to-node mapping and the optional HGNC table of step 1.
- It builds and loads up to two profiles (`outputs`): `<name>_norm`, the
  normalized values, of kind `rates_basic` by default (or `init_cond`,
  `rates_advanced`); and `<name>_bin`, the binary values, of kind `init_cond`
  by default (or `mutants`). Genes are mapped to nodes as in the original's
  `inverse_mapping`: the mean for normalized values, agreement of all genes for
  binary values, whatever the profile kind. Each is also written as a CSV.
- The range threshold uses every gene of the matrix (cheap); the other
  statistics are computed only for the genes of the model (or the mapping).
  The result is the same as classifying every gene.
- The report gives, for each gene of the model, its category and statistics,
  and why discarded genes were dropped. Genes of the model missing from the
  reference, or with no value, are reported and have no value.
- Patients and genes beyond the limits of spec 02 (5,000 patients, 500 columns)
  are an error, as for `load_profile`.

## Out of scope

Protein (RPPA) processing and the mutations + RNA merge, until they are planned.
