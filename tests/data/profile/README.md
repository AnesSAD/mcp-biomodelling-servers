# PROFILE parity reference

Used by `tests/test_profile_parity.py` (spec 10). Everything comes from
[sysbio-curie/PROFILE](https://github.com/sysbio-curie/PROFILE) at commit
`87db279`; see [LICENSE-PROFILE](LICENSE-PROFILE).

| File | Content |
|---|---|
| `Fumia2013.{bnd,cfg,reggraph}` | The original model, unchanged |
| `Fumia_META_mutCNA_20.csv`, `Fumia_META_RNA_norm_20.csv` | Header and the lines of the first 20 patients of `Fumia_META_mutCNA.csv`, from both METABRIC profile files, unchanged |
| `reference.json.gz` | Per case and patient: the rate parameters and initial states of the original's edited `.cfg`, and the output probabilities it reported |

The reference was produced by the unmodified `MaBoSS_specific.py` and its Linux
MaBoSS binary. To regenerate it (needs Docker; takes about two and a half hours
on an Apple-silicon Mac, under x86-64 emulation):

```bash
python scripts/profile_parity/generate_reference.py WORKDIR --write-fixtures
```

Results of the full study: `docs/profile-parity.md`.
