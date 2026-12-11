"""Write the invented RNA inputs of this folder (deterministic).

    python tests/data/profile/rna/make_inputs.py

One gene per rule of the original classification, plus filler genes that set
the range threshold. Values are invented and non-negative (so that log2(x + 1)
applies). Gene names are made up, except that they look like symbols.
"""
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent


def genes(rng: np.random.Generator, n: int) -> dict[str, np.ndarray]:
    high = int(n * 0.3)
    zeros = int(n * 0.6)
    drop = int(n * 0.97)
    with_na = rng.normal(8, 1.5, n)
    with_na[rng.choice(n, n // 10, replace=False)] = np.nan
    table = {
        "BIMODAL": np.r_[rng.normal(3, 0.4, n - n // 2), rng.normal(9, 0.4, n // 2)],
        "BIMSKEW": np.r_[rng.normal(10, 0.5, n - high), rng.normal(4, 0.5, high)],  # high mode first
        "UNIMODAL": rng.normal(8, 1.5, n),
        "LOGNORM": rng.lognormal(1.5, 0.5, n),
        "ZEROINF": np.r_[np.zeros(zeros), rng.exponential(4, n - zeros)],
        "DROPOUT": np.r_[np.zeros(drop), rng.uniform(5, 10, n - drop)],
        "FLAT": 7 + rng.uniform(0, 0.01, n),
        "CONSTANT": np.full(n, 5.0),
        "WITHNA": with_na,
        "OLDNAME": rng.normal(6, 1, n),  # renamed NEWNAME through symbols.txt
        "TWICE": rng.normal(6, 1, n),  # on two lines: left out
    }
    for i in range(30):
        table[f"FILL{i:02d}"] = np.abs(rng.normal(8, 0.5 + i / 10, n))
    return {name: np.clip(values, 0, None) for name, values in table.items()}


def write(path: Path, prefix: str, n: int, seed: int) -> None:
    rng = np.random.default_rng(seed)
    table = genes(rng, n)
    rows = [("TWICE", "9101", table["TWICE"] + 1)]  # the second line of TWICE
    samples = [f"{prefix}-{i:03d}" for i in range(n)]
    with path.open("w") as handle:
        handle.write("\t".join(["Hugo_Symbol", "Entrez_Gene_Id", *samples]) + "\n")
        for entrez, (name, values) in enumerate(table.items(), start=9000):
            rows.insert(0, (name, str(entrez if name != "TWICE" else 9100), values))
        for name, entrez, values in sorted(rows, key=lambda row: (row[0], row[1])):
            cells = ["NA" if np.isnan(v) else f"{v:.6f}" for v in values]
            handle.write("\t".join([name, entrez, *cells]) + "\n")


if __name__ == "__main__":
    write(HERE / "expression.txt", "P", 80, seed=11)
    write(HERE / "reference.txt", "N", 60, seed=12)
    entrez_of_oldname = 9000 + list(genes(np.random.default_rng(0), 10)).index("OLDNAME")
    (HERE / "symbols.txt").write_text(
        "HGNC ID\tApproved Symbol\tEntrez Gene ID\n" f"HGNC:0001\tNEWNAME\t{entrez_of_oldname}\n"
    )
