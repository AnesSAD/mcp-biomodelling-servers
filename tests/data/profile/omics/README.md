# Mutant-profile reference

Used by `tests/test_profile_omics.py` (spec 11).

The inputs (`mutations.txt`, `cna.txt`, `mapping.txt`, `oncokb.txt`,
`drivers.csv`, `symbols.txt`) are **invented**: they use real gene names, but the
samples, variant effects and driver values are made up, one case per rule. They
contain no patient data and nothing from OncoKB.

`expected_{mutations,CNA,mutCNA}.csv` were produced from them by the R code of
the original [sysbio-curie/PROFILE](https://github.com/sysbio-curie/PROFILE)
notebook `Fumia_TCGA_profiles.Rmd` at commit `87db279`. To regenerate them
(needs Docker and network access):

```bash
python scripts/profile_parity/generate_profile_reference.py WORKDIR --fixtures-only --write-fixtures
```
