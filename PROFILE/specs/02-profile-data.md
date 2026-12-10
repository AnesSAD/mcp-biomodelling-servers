# 02 — Profile data

Status: Accepted (2026-12-09)

## Purpose

Defines the format of the profile tables the server accepts, how gene-level
data relate to model nodes, and what is validated when a profile is loaded.

## Background

Original profile files (`Results/Profiles/*.csv`, reference commit `87db279`):

- R `write.csv` output. The first column has an empty header (`""`) and holds
  the patient ID. The other columns are model **node names**. Missing values
  are `NA`.
  ```
  "","AKT","AMP_ATP","AMPK",...
  "MB-0002",NA,NA,NA,...,0,...,1,...
  ```
- **Binary profiles** (values 0/1/NA): `*_mutations`, `*_CNA`, `*_RNA`,
  `*_mutCNA`, `*_mutRNA`, …
- **Continuous profiles** (values in [0,1]/NA): `*_RNA_norm`, `*_prot_norm`, …
- Gene → node mapping happens upstream in R (`inverse_mapping` in
  `Scripts/Profiles/Fumia_META_profiles.Rmd`, ~line 695). It reads
  `Models/<model>/<model>_namesToHugo_curated.txt`, a two-column tab-separated
  file: `Node` and a comma-separated list of HGNC symbols. Some nodes map to
  several genes; e.g. in Fumia, `CyclinD` maps to `CCND1, CCND2, CCND3`.
  - **Continuous profiles**: the node value is the mean of its genes.
  - **Binary profiles**: the node value is the mean of its genes, kept only if
    it is exactly 0 or 1, i.e. all genes agree. Otherwise it is NA.
- `MaBoSS_specific.py` reads the CSV with pandas and renames `Unnamed: 0` to
  `Name` (lines ~185–230). It silently ignores NA values. It does not check
  that the columns are model nodes: unknown columns produce `sed` commands
  that do nothing.
- When several profile kinds are given, only patients present in **all** of
  them are simulated (`set.intersection`, line 242).

## Proposal

### Format

- CSV, comma-separated, with a header row. The first column is the patient ID
  and may have an empty header. The other columns are node names, or gene
  symbols if a mapping is supplied (see below).
- Missing value tokens: `NA`, empty cell, `NaN`.
- One file per profile kind. The kind is given by the agent at load time; it
  is not inferred from the file name.
- Inline CSV text is accepted, like model input (spec 01).

### Value domains per kind

| Kind | Allowed values |
|---|---|
| `mutants` | 0, 1, NA |
| `init_cond` | [0,1], NA (binary values allowed) |
| `rates_basic` | [0,1], NA |
| `rates_advanced` | [0,1], NA |

Out-of-range values are an error, never silently clipped.

### Gene-level profiles (optional mapping)

If the agent provides a mapping file in the original `namesToHugo` format, the
profile columns may be gene symbols. The server then aggregates them to nodes
with the original rules: the mean for continuous profiles, and for binary
profiles the agreement rule (all genes 0, or all genes 1, otherwise NA).

### Validation report (returned at load)

- Number of patients and columns.
- Columns that match model nodes, and columns that do not (with close-name
  suggestions, e.g. a case mismatch).
- For nodes that only accept some kinds (e.g. no `$u_`/`$d_` parameter, see
  spec 01): the columns that will be ignored for this kind.
- Per-patient coverage: number of non-NA nodes. Patients with zero coverage
  are flagged; they would be identical to the WT model.
- Duplicate patient IDs and duplicate columns are an error.

### Several profiles in one session

A session may hold several profiles, each with a name and a kind. A cohort run
(spec 04) chooses which profiles to combine.

## Implementation notes

Points the spec left open, settled while implementing (checked against
reference commit `87db279`):

- **Mapping file format.** Tab-separated, header `Node<TAB>HGNC.symbols`, one
  row per node, genes comma-separated (spaces removed), a node may have no gene.
  The header is skipped when its first cell is `Node`. A node repeated on
  several lines collects all its genes, as in the original.
- **Aggregation is chosen by kind**, not by the data: `mutants` uses the
  agreement rule, the three other kinds use the mean. The mean skips missing
  values (`rowMeans(na.rm=T)`); a node is built from the genes that are columns
  of the CSV, and has no column if none is. Gene symbols match exactly (case
  sensitive), as in the original.
- **Profile with no usable column.** If no column matches (no node name, or no
  mapped gene), loading fails with the unmatched names and suggestions instead
  of storing an empty profile (decision 1 applies when at least one column
  matches). With a mapping, unmatched columns that are node names trigger a
  warning to load the profile without a mapping.
- **"Ignored for this kind".** `init_cond`: never. `rates_basic`, `mutants`:
  nodes without `$u_`/`$d_`. `rates_advanced`: nodes that regulate no node having
  `$u_`/`$d_` (input nodes always count, they take the value as initial state;
  dual regulators count as regulators).
- **Coverage** is *effective*: non-missing values in columns that are not ignored
  for the kind. Zero-coverage patients are those the kind would leave identical
  to the generic model.
- **Profiles are immutable and named once per session.** Loading under an existing
  name is refused, so that run manifests (spec 04) keep pointing to the same data.
  The hash covers the kind, the patient order and the node-level values (columns
  sorted), not the file layout, the dropped columns or the gene-level input.
- **Patient intersection** (decision 3) is reported by `list_profiles` (common
  patients and, per profile, how many it would lose) and implemented as
  `patient_intersection`, which cohort runs (spec 04) reuse.
- **Value checks are on the CSV values**, before aggregation: a gene value must
  already be in range (0/1 for `mutants`).
- Values are stored as given; the 5-decimal rounding of spec 03 applies when a
  personalization is computed.

## Decisions

1. **Unknown columns.** **Decided (2026-12-09):** warn, drop them, and keep loading.
   The validation report lists them with close-name suggestions.
2. **Gene → node mapping in V1.** **Decided (2026-12-09):** supported, in the
   original `namesToHugo` format, with the original aggregation rules.
3. **Patients missing from some profiles.** **Decided (2026-12-09):** intersection,
   as in the original; excluded patients are reported.
4. **Size limits.** **Decided (2026-12-09):** up to 5,000 patients and 500 columns
   per file; inline text up to the existing inline-source limit.
5. **Accepted formats.** **Decided (2026-12-09):** CSV only.

## Out of scope

Producing profiles from raw data (spec 11). Downloading data.
