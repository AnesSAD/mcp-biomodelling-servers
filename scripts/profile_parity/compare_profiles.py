"""Profile generation against the original code on its own data (spec 11).

    python scripts/profile_parity/compare_profiles.py WORKDIR

``WORKDIR`` is the directory filled by ``generate_profile_reference.py``. Run
from the repository root with the project's environment. Prints the figures of
docs/profile-parity.md.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import pandas as pd  # noqa: E402

from PROFILE.services.model import load_model  # noqa: E402
from PROFILE.services.omics import build_mutant_profile  # noqa: E402
from PROFILE.services.profiles import read_mapping  # noqa: E402

DATA = Path(__file__).resolve().parents[2] / "tests" / "data" / "profile"


def compare(ours: pd.DataFrame, reference: Path) -> str:
    """Cell-by-cell comparison on the patients and nodes of ``reference``."""
    expected = pd.read_csv(reference, index_col=0)
    patients = [p for p in expected.index if p in ours.index]
    nodes = [c for c in expected.columns if c in ours.columns]
    a, b = expected.loc[patients, nodes].astype(float), ours.loc[patients, nodes].astype(float)
    different = ~((a == b) | (a.isna() & b.isna()))
    by_node = {node: int(n) for node, n in different.sum().items() if n}
    return (
        f"patients {len(expected)} there, {len(ours)} ours, {len(expected) - len(patients)} missing, "
        f"{len(ours) - len(patients)} extra; nodes only there {sorted(set(expected.columns) - set(nodes))}, "
        f"only ours {sorted(set(ours.columns) - set(nodes))}; {different.size} cells, "
        f"{int(different.to_numpy().sum())} differ, {int(a.notna().to_numpy().sum())} with a value"
        + (f"; differing by node {by_node}" if by_node else "")
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("workdir", type=Path)
    workdir = parser.parse_args().workdir.resolve()
    original, study = workdir / "original", workdir / "study" / "Results" / "Profiles"
    model = load_model(DATA / "Fumia2013.bnd", DATA / "Fumia2013.cfg")
    mapping = read_mapping(original / "Models/Fumia2013/Fumia_namesToHugo_curated.txt")
    common = original / "Data/Common"
    tables = {"oncokb_path": common / "allAnnotatedVariants.txt", "drivers_path": common / "2020_pancancer.csv"}
    tcga_mutations = {"mutations_path": original / "Data/TCGA/data_mutations_extended.txt", "sample_id_length": 15}
    tcga_cna = {"cna_path": original / "Data/TCGA/data_CNA.txt", "symbols_path": common / "HUGO_Entrez.txt"}
    cases = {
        "TCGA_mutations": {**tcga_mutations, **tables},
        "TCGA_CNA": tcga_cna,
        "TCGA_mutCNA": {**tcga_mutations, **tcga_cna, **tables},
        "META_mutations": {"mutations_path": original / "Data/METABRIC/data_mutations_extended.txt", **tables},
    }
    for case, inputs in cases.items():
        result = build_mutant_profile("study", model, mapping=mapping, **inputs)
        print(f"## {case}")
        if result.mutations:
            print("   mutations:", result.mutations)
        if result.copy_number:
            print("   copy number:", result.copy_number)
        print("   only in one source:", len(result.only_in_mutations), len(result.only_in_cna))
        print("   against the original code:", compare(result.profile.frame, study / f"Fumia_{case}.csv"))
        print("   against the published file:", compare(
            result.profile.frame, original / "Results/Profiles" / f"Fumia_{case}.csv"
        ))


if __name__ == "__main__":
    main()
