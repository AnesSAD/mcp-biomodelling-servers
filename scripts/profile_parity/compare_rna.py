"""RNA profiles (spec 11, step 2) against the original R functions, gene by gene.

    python scripts/profile_parity/compare_rna.py WORKDIR

``WORKDIR`` is the directory filled by ``generate_profile_reference.py``. Run
from the repository root with the project's environment. For every case of
``study_rna`` and ``fixtures_rna`` it runs our code on the same staged inputs and
compares, on the genes both have (the original keeps genes on several lines under
``SYMBOL-ENTREZ``; we leave them out): categories, the statistics behind them,
normalized values and binary values. Prints the figures of docs/profile-parity.md.

    python scripts/profile_parity/compare_rna.py WORKDIR --metabric MATRIX

also compares, on Fumia2013's nodes, with the original's published METABRIC
profiles (``Fumia_META_RNA_norm.csv``, ``Fumia_META_RNA.csv``). MATRIX is the
public cBioPortal matrix ``public/brca_metabric/data_mrna_illumina_microarray.txt``
(datahub commit 86690e1, SHA-256 4470069455a4ed38...), restricted here to the
published patients. Its data version is not the one of 2018: expect differences.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from generate_profile_reference import RNA_FIXTURE_CASES, RNA_STUDY  # noqa: E402

from PROFILE.services.model import load_model  # noqa: E402
from PROFILE.services.omics import read_symbols  # noqa: E402
from PROFILE.services.profiles import read_mapping  # noqa: E402
from PROFILE.services.rna import (  # noqa: E402
    build_rna_profiles,
    read_expression,
    score_genes,
)

DATA = Path(__file__).resolve().parents[2] / "tests" / "data" / "profile"
METABRIC_SHA256 = "4470069455a4ed38ffed5d12513e468bbf5b9a57d66fa1162e7bd9a64889ab7a"

STATISTICS = {"BI": "bimodality_index", "Dip": "dip_p_value", "DenPeak": "density_peak"}


def ours(directory: Path, expression: str, reference: str, transform: str):
    symbols = read_symbols(directory / "Data/Common/HUGO_Entrez.txt")
    patients, _ = read_expression(directory / expression, None, label="expression", symbols=symbols, transform=transform)
    ref = patients
    if reference != "-":
        ref, _ = read_expression(directory / reference, None, label="reference", symbols=symbols, transform=transform)
    return score_genes(patients, ref, ("normalized", "binary")), ref


def compare_case(directory: Path, case: str, inputs: tuple[str, str, str]) -> dict:
    scores, reference = ours(directory, *inputs)
    results = directory / "Results" / "RNA"
    criteria = pd.read_csv(results / f"{case}_criteria.csv", keep_default_na=False, na_values=["NA"]).set_index("Gene")
    theirs = {
        "normalized": pd.read_csv(results / f"{case}_norm.csv", index_col=0),
        "binary": pd.read_csv(results / f"{case}_bin.csv", index_col=0),
    }
    mine = {c.gene: c for c in scores.criteria}
    genes = sorted(set(mine) & set(criteria.index))
    category_r = criteria.loc[genes, "Category"]
    category_py = pd.Series({g: mine[g].category for g in genes})
    differing = category_r[category_r != category_py]

    report = {
        "genes": len(genes),
        "only_r": len(set(criteria.index) - set(mine)),
        "only_ours": len(set(mine) - set(criteria.index)),
        "threshold_r": float(criteria["Amplitude"].median()) / 10,
        "threshold_ours": reference.range_threshold,
        "categories_r": category_r.value_counts().to_dict(),
        "category_differences": [
            (g, category_r[g], category_py[g], {k: criteria.loc[g, k] for k in ("BI", "Dip", "Kurtosis", "DenPeak")})
            for g in differing.index
        ],
    }
    for column, attribute in STATISTICS.items():
        a = criteria.loc[genes, column].astype(float).to_numpy()
        b = np.array([np.nan if getattr(mine[g], attribute) is None else getattr(mine[g], attribute) for g in genes])
        both = ~np.isnan(a) & ~np.isnan(b)
        report[f"max_abs_{column}"] = float(np.max(np.abs(a[both] - b[both]))) if both.any() else 0.0
        report[f"na_mismatch_{column}"] = int(np.sum(np.isnan(a) != np.isnan(b)))
    kurt_r = criteria.loc[genes, "Kurtosis"].astype(float).to_numpy()
    kurt_py = np.array([np.nan if mine[g].excess_kurtosis is None else mine[g].excess_kurtosis for g in genes])
    both = ~np.isnan(kurt_r) & ~np.isnan(kurt_py)
    report["max_abs_Kurtosis"] = float(np.max(np.abs(kurt_r[both] - kurt_py[both]))) if both.any() else 0.0

    same = [g for g in genes if g not in differing.index]  # values compared where the category agrees
    for output, table in theirs.items():
        table = table.reindex(index=scores.tables[output].index)
        a = table[same].to_numpy(dtype=float)
        b = scores.tables[output][same].to_numpy(dtype=float)
        na = np.isnan(a) != np.isnan(b)
        both = ~np.isnan(a) & ~np.isnan(b)
        delta = np.abs(a - b)[both]
        report[output] = {
            "cells": int(a.size),
            "with_value_r": int((~np.isnan(a)).sum()),
            "na_mismatch": int(na.sum()),
            "max_abs": float(delta.max()) if delta.size else 0.0,
            "above_1e-6": int((delta > 1e-6).sum()),
            "above_1e-3": int((delta > 1e-3).sum()),
        }
        if output == "normalized":
            per_category = {}
            for category in ("Bimodal", "Unimodal", "ZeroInf"):
                columns = [i for i, g in enumerate(same) if category_py[g] == category]
                d = np.abs(a[:, columns] - b[:, columns])[both[:, columns]]
                per_category[category] = float(d.max()) if d.size else 0.0
            report[output]["max_abs_by_category"] = per_category
    return report


def restrict_samples(source: Path, target: Path, samples: set[str]) -> int:
    """Copy ``source`` keeping the gene columns and the sample columns in ``samples``."""
    with source.open() as handle, target.open("w") as out:
        header = handle.readline().rstrip("\n").split("\t")
        keep = [i for i, name in enumerate(header) if i < 2 or name in samples]
        out.write("\t".join(header[i] for i in keep) + "\n")
        for line in handle:
            cells = line.rstrip("\n").split("\t")
            out.write("\t".join(cells[i] for i in keep) + "\n")
    return len(keep) - 2


def compare_metabric(workdir: Path, matrix: Path) -> None:
    import hashlib

    digest = hashlib.sha256()
    with matrix.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 24), b""):
            digest.update(block)
    if digest.hexdigest() != METABRIC_SHA256:
        print(f"WARNING: {matrix} is not the pinned version ({digest.hexdigest()[:12]}...)")
    original = workdir / "original"
    published = {
        "normalized": pd.read_csv(original / "Results/Profiles/Fumia_META_RNA_norm.csv", index_col=0),
        "binary": pd.read_csv(original / "Results/Profiles/Fumia_META_RNA.csv", index_col=0),
    }
    patients = set(published["normalized"].index)
    restricted = workdir / "metabric_published_patients.txt"
    kept = restrict_samples(matrix, restricted, patients)
    print(f"## METABRIC against the published profiles: {kept} of {len(patients)} published patients in the matrix")
    model = load_model(DATA / "Fumia2013.bnd", DATA / "Fumia2013.cfg")
    result = build_rna_profiles(
        "meta", model, restricted, transform="none",
        mapping=read_mapping(original / "Models/Fumia2013/Fumia_namesToHugo_curated.txt"),
        symbols_path=original / "Data/Common/HUGO_Entrez.txt",
    )
    counts = pd.Series([c.category for c in result.criteria]).value_counts().to_dict()
    print(f"   our categories of the model's genes: {counts}; threshold {result.range_threshold:.4g}")
    for output, expected in published.items():
        mine = result.profiles[output].frame
        rows = [p for p in expected.index if p in mine.index]
        nodes = [n for n in expected.columns if n in mine.columns]
        a = expected.loc[rows, nodes].to_numpy(dtype=float)
        b = mine.loc[rows, nodes].to_numpy(dtype=float)
        both = ~np.isnan(a) & ~np.isnan(b)
        line = (
            f"   {output}: {len(rows)} patients x {len(nodes)} nodes; nodes only published "
            f"{sorted(set(expected.columns) - set(nodes))}, only ours {sorted(set(mine.columns) - set(nodes))}; "
            f"value in one only: {int((np.isnan(a) != np.isnan(b)).sum())} of {a.size}"
        )
        delta = np.abs(a - b)[both]
        if output == "normalized":
            per_node = pd.Series(np.nanmax(np.where(both, np.abs(a - b), np.nan), axis=0), index=nodes)
            line += (
                f"; |difference| median {np.median(delta):.3g}, 95% {np.quantile(delta, 0.95):.3g}, "
                f"max {delta.max():.3g}; above 0.05: {int((delta > 0.05).sum())} of {delta.size}"
                f"; nodes with max > 0.05: {sorted(per_node[per_node > 0.05].index)}"
            )
        else:
            line += f"; both with a value: {int(both.sum())}, equal {int((delta == 0).sum())}"
        print(line)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("workdir", type=Path)
    parser.add_argument("--metabric", type=Path, help="Public cBioPortal METABRIC microarray matrix")
    args = parser.parse_args()
    workdir = args.workdir.resolve()
    if args.metabric:
        compare_metabric(workdir, args.metabric.resolve())
    for folder, cases in (("study_rna", RNA_STUDY), ("fixtures_rna", RNA_FIXTURE_CASES)):
        if not (workdir / folder / "Results" / "RNA").is_dir():
            print(f"## {folder}: not run")
            continue
        for case, inputs in cases.items():
            report = compare_case(workdir / folder, case, inputs)
            print(f"## {folder} / {case}")
            for key, value in report.items():
                if key == "category_differences":
                    print(f"   category_differences: {len(value)}")
                    for item in value[:20]:
                        print(f"      {item}")
                else:
                    print(f"   {key}: {value}")


if __name__ == "__main__":
    main()
