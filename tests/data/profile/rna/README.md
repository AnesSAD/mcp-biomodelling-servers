# RNA-profile reference

Used by `tests/test_profile_rna.py` (spec 11, step 2).

The inputs (`expression.txt`, `reference.txt`, `symbols.txt`) are **invented**
by `make_inputs.py` (seeded, so it rewrites the same files): one gene per rule of
the original classification (bimodal, bimodal with the high mode first,
unimodal, log-normal, zero-inflated, over 95% zeros, small range, constant,
missing values, a symbol renamed through the HGNC table, a symbol on two lines),
plus filler genes that set the range threshold. They contain no patient data.

`expected_{self,reference_log}_{criteria,norm,bin}.csv` were produced from them
by the RNA functions of the original
[sysbio-curie/PROFILE](https://github.com/sysbio-curie/PROFILE) notebook
`Fumia_TCGA_profiles.Rmd` at commit `87db279`, run unchanged in R 4.2.2 with
mclust 6.0.0, diptest 0.76-0 and moments 0.14.1. `self` classifies the
expression matrix on itself; `reference_log` applies `log2(x + 1)` to both
matrices and scores the expression matrix against the reference. To regenerate
them (needs Docker and network access):

```bash
python scripts/profile_parity/generate_profile_reference.py WORKDIR --rna-only --fixtures-only --write-fixtures
```
