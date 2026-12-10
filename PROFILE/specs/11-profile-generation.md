# 11 — Profile generation (future)

Status: step 1 (mutations and CNA) implemented 2026-12-10; RNA and proteins are
future work.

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

- **Classification of each gene's distribution** across the cohort:
  - *discarded* (too little variation);
  - *zero-inflated*;
  - *bimodal*: Bimodality Index (Wang et al. 2009) > 1.5, Hartigan's dip test
    p < 0.05, and kurtosis < 1;
  - *unimodal*.
- **Binarization**: bimodal genes use a 2-component Gaussian mixture with
  equal variances (`Mclust`, model "E"). Other categories have their own
  rules.
- **Normalization to [0,1]**: bimodal genes → posterior probability of the
  high component. Unimodal genes → sigmoid `1/(1+e^(−λx))` with
  `λ = log(3)/MAD`. Zero-inflated genes → their own rule.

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

## Implementation notes (2026-12-10)

- `PROFILE/services/omics.py`, tool `build_mutant_profile`. Parity: identical to
  the original code and published files for TCGA mutations, CNA and merged
  profiles and METABRIC mutations (`docs/profile-parity.md`).
- The original renames copy-number genes through a HUGO/Entrez table. This
  matters (`FIGF` → `VEGFD` in Fumia), hence the optional `symbols_path`.
- Extension: `HGVSp_Short` is accepted when `MA:protein.change` is absent.

## Out of scope

RNA and protein processing, until it is planned.
