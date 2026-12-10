"""The one-time parity study of spec 10; prints the figures of docs/profile-parity.md.

    python scripts/profile_parity/compare.py WORKDIR

``WORKDIR`` is the directory filled by ``generate_reference.py``. Run from the
repository root with the project's environment.
"""
from __future__ import annotations

import argparse
import sys
import tempfile
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from scipy.stats import pearsonr, spearmanr  # noqa: E402

from PROFILE.services.model import load_model  # noqa: E402
from tests.profile_parity_support import (  # noqa: E402
    load_generic,
    load_profiles,
    load_reference,
    personalized,
    simulate,
    state_mismatches,
    tolerance,
)

MODEL = "Models/Fumia2013/Fumia2013"
PUBLISHED = {
    "published_list2": "resultsN_META_mutations_asMutants_RNA_asTransition_2.txt",
    "published_list5": "resultsN_META_mutations_asMutants_RNA_asTransition_5.txt",
}
COHORT_CASE = {"mutants": "mutCNA", "rates_basic": "RNA_norm"}  # what the published runs used


def table(path: Path) -> tuple[list[str], dict[str, dict[str, float]]]:
    """A result file of the original: output names and each patient's probabilities."""
    header, *rows = [line.split() for line in path.read_text().splitlines() if line.strip()]
    outputs = header[3:-1]
    complete = [row for row in rows if len(row) == len(header)]
    return outputs, {row[1]: dict(zip(outputs, map(float, row[3:-1]), strict=True)) for row in complete}


def differences(found: dict, expected: dict, samples: int) -> dict:
    pairs = [(found[p][n], v) for p, outputs in expected.items() for n, v in outputs.items()]
    gaps = [abs(a - b) for a, b in pairs]
    return {
        "values": len(pairs),
        "max": round(max(gaps), 4),
        "mean": round(sum(gaps) / len(gaps), 5),
        "beyond_tolerance": sum(abs(a - b) > tolerance(a, b, samples) for a, b in pairs),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("workdir", type=Path)
    workdir = parser.parse_args().workdir.resolve()
    original, staged = workdir / "original", workdir / "stage"
    reference = load_reference(workdir / "reference.json.gz")
    subsets = {name: staged / f"Results/Profiles/subset_{name}.csv" for name in ("mutCNA", "RNA_norm")}
    model = load_generic(staged / "Models/Fumia2013")
    wt = reference["cases"]["wt"]["patients"]["WT"]["outputs"]

    print("## 1. The container against the published results (same 20 patients)")
    for run, name in PUBLISHED.items():
        _, ours = table(staged / f"Results/Simulations/{run}.txt")
        _, published = table(original / "Results/Simulations" / name)
        same = {p: published[p] for p in ours}
        identical = sum(ours[p][n] == v for p, outputs in same.items() for n, v in outputs.items())
        print(run, differences(ours, same, 1000), "identical:", identical)

    print("\n## 2. Personalized parameters and initial states")
    for case, entry in reference["cases"].items():
        profiles = load_profiles(model, entry["profiles"], subsets)
        wrong = {}
        changed = 0
        for patient, record in entry["patients"].items():
            found = state_mismatches(model, personalized(model, patient, profiles), reference, record)
            changed += len(record["params"])
            if found:
                wrong[patient] = found[:5]
        print(f"{case}: {len(entry['patients'])} patients, {changed} changed parameters, mismatched patients: {len(wrong)}")
        for patient, found in wrong.items():
            print("   ", patient, found)

    print("\n## 3. Simulated probabilities, 20 patients, 1000 samples")
    for case, entry in reference["cases"].items():
        if case == "wt":
            continue
        with tempfile.TemporaryDirectory() as directory:
            found = simulate(
                model, load_profiles(model, entry["profiles"], subsets), entry["outputs"], Path(directory),
                patients=list(entry["patients"]), sample_count=1000, workers=8,
            )
        expected = {"WT": wt, **{p: r["outputs"] for p, r in entry["patients"].items()}}
        apart = sum(
            abs(r["outputs"][n] - wt[n]) > tolerance(r["outputs"][n], wt[n], 1000)
            for r in entry["patients"].values() for n in wt
        )
        print(case, differences(found, expected, 1000), "patient values distinguishable from WT:", apart)

    print("\n## 4. Whole METABRIC cohort, mutants + rates_basic, against the published files")
    files = {
        "mutCNA": original / "Results/Profiles/Fumia_META_mutCNA.csv",
        "RNA_norm": original / "Results/Profiles/Fumia_META_RNA_norm.csv",
    }
    profiles = load_profiles(model, COHORT_CASE, files)
    for name in PUBLISHED.values():
        outputs, published = table(original / "Results/Simulations" / name)
        started = time.monotonic()
        with tempfile.TemporaryDirectory() as directory:
            found = simulate(model, profiles, outputs, Path(directory), sample_count=1000, workers=8)
        found.pop("WT")
        shared = sorted(set(found) & set(published))
        print(
            f"{name}: published {len(published)}, ours {len(found)}, compared {len(shared)}, "
            f"{time.monotonic() - started:.0f} s"
        )
        print("   all", differences(found, {p: published[p] for p in shared}, 1000))
        for output in outputs:
            ours = [found[p][output] for p in shared]
            theirs = [published[p][output] for p in shared]
            if len(set(theirs)) < 2 or len(set(ours)) < 2:
                print(f"   {output}: constant (ours {min(ours)}-{max(ours)}, published {min(theirs)}-{max(theirs)})")
                continue
            print(
                f"   {output}: pearson {pearsonr(ours, theirs)[0]:.4f}, spearman {spearmanr(ours, theirs)[0]:.4f}, "
                f"max diff {max(abs(a - b) for a, b in zip(ours, theirs, strict=True)):.3f}, sd {_sd(theirs):.3f}"
            )

    print("\n## 5. The .reggraph against the graph derived from the logic")
    derived = load_model(staged / f"{MODEL}.bnd", staged / f"{MODEL}.cfg")
    differing = []
    for node in model.nodes:
        file_graph, logic_graph = model.nodes[node].regulation, derived.nodes[node].regulation
        for role in ("activators", "inhibitors"):
            a = set(getattr(file_graph, role)) | set(file_graph.dual)
            b = set(getattr(logic_graph, role)) | set(logic_graph.dual)
            if a != b:
                differing.append(f"{node} {role}: only in .reggraph {sorted(a - b)}, only in logic {sorted(b - a)}")
    print(f"{len(differing)} node/role differences")
    for line in differing:
        print("   ", line)
    entry = reference["cases"]["rates_advanced"]
    with tempfile.TemporaryDirectory() as directory:
        found = simulate(
            derived, load_profiles(derived, entry["profiles"], subsets), entry["outputs"], Path(directory),
            patients=list(entry["patients"]), sample_count=1000, workers=8,
        )
    found.pop("WT")
    print("rates_advanced without the .reggraph:", differences(found, {p: r["outputs"] for p, r in entry["patients"].items()}, 1000))


def _sd(values: list[float]) -> float:
    mean = sum(values) / len(values)
    return (sum((v - mean) ** 2 for v in values) / (len(values) - 1)) ** 0.5


if __name__ == "__main__":
    main()
