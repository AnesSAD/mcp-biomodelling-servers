"""Produce the parity reference by running the original PROFILE (spec 10).

    python scripts/profile_parity/generate_reference.py WORKDIR [--write-fixtures]

Needs Docker and network access (the original repository's files and the base
image). The original script and binary run only inside a container, without
network. ``WORKDIR`` receives the downloads, the staged run and
``reference.json.gz``; ``--write-fixtures`` also refreshes ``tests/data/profile``.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import re
import shutil
import subprocess
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
FIXTURES = HERE.parents[1] / "tests" / "data" / "profile"
COMMIT = "87db279aa064efd5c923560f0aefac653a79a9e6"
SOURCE = f"https://raw.githubusercontent.com/sysbio-curie/PROFILE/{COMMIT}/"
IMAGE = "profile-parity:original"
PATIENTS = 20

MODEL = "Models/Fumia2013/Fumia2013"
FILES = {
    "LICENSE": "29882a1171f2dfb00c7c9fcb9f5c8b96761e4215f910c47e864f20b230df9bb0",
    "MaBoSS/Linux/MaBoSS_150n": "41282a9238145715fcc5af02921b5ac32caecd294b4d56de68eb6c1793d54d28",
    f"{MODEL}.bnd": "5f1f76f73c2e191799dd62b396fb862ea02a27f5c3d8c69ac93a6c76ab973f4e",
    f"{MODEL}.cfg": "26cf98dfeb7acf7c1c0920afc2621ff903dde7807142cea852368e0fd06c2f20",
    f"{MODEL}.reggraph": "51a74d8fef85c86b3a97a295c0a4e2b26570a2d9755016bffa16d96efd3429f5",
    "Results/Profiles/Fumia_META_RNA_norm.csv": "389e2a7749e297674b8ebae68bef10edb058d983f90e28e7d8bc35ed9fd109d0",
    "Results/Profiles/Fumia_META_mutCNA.csv": "df2cb26fe65d9299a6f4957a9622ec058be9dce62471cb30f338b28b91654ba7",
    "Results/Simulations/resultsN_META_mutations_asMutants_RNA_asTransition_2.txt":
        "c21b74cee0165688eacf62888845c311daf5922a25acd37e905910b5c3e2a303",
    "Results/Simulations/resultsN_META_mutations_asMutants_RNA_asTransition_5.txt":
        "8400dfc077acbe15d52f2622c7861ccd2c89774f7bd7cea2afd9bb73c4952962",
    "Scripts/Simulations/MBSS_FormatTable.pl": "2c17d95a9278d08456fe29139741fc21a70601e73c7e72fcf04294f749518643",
    "Scripts/Simulations/MaBoSS_specific.py": "412d275e1763fae7f86ace8fea90972796180a293949cba4f5da7caf891a1c51",
    "Scripts/Simulations/extract_output_probas.R": "0ac1ae9575c694feed66811b91a6ae65b8294beef21d8706ba9f6ee33b25b99f",
}
SUBSETS = {"mutCNA": "Results/Profiles/Fumia_META_mutCNA.csv", "RNA_norm": "Results/Profiles/Fumia_META_RNA_norm.csv"}
CASES = {  # case -> profile kind -> subset, as in run_original.sh
    "wt": {},
    "mutants": {"mutants": "mutCNA"},
    "init_cond": {"init_cond": "RNA_norm"},
    "rates_basic": {"rates_basic": "RNA_norm"},
    "rates_advanced": {"rates_advanced": "RNA_norm"},
    "mutants_rates_basic": {"mutants": "mutCNA", "rates_basic": "RNA_norm"},
    "all_methods": {"mutants": "mutCNA", "init_cond": "RNA_norm", "rates_basic": "RNA_norm", "rates_advanced": "RNA_norm"},
}


def fetch(directory: Path, files: dict[str, str] = FILES) -> None:
    """Download the original files, refusing any whose content differs from the pinned digest."""
    for name, digest in files.items():
        path = directory / name
        if not path.is_file():
            path.parent.mkdir(parents=True, exist_ok=True)
            with urllib.request.urlopen(SOURCE + name, timeout=120) as response:
                path.write_bytes(response.read())
        found = hashlib.sha256(path.read_bytes()).hexdigest()
        if found != digest:
            raise SystemExit(f"{path} has SHA-256 {found}, expected {digest}")


def stage(original: Path, staged: Path) -> None:
    """Copy the files and cut both profiles to the same patients, keeping their lines verbatim."""
    shutil.rmtree(staged, ignore_errors=True)
    shutil.copytree(original, staged)
    (staged / "MaBoSS/Linux/MaBoSS_150n").chmod(0o755)
    patient = lambda line: line.split(",", 1)[0].strip('"')  # noqa: E731
    first = (staged / SUBSETS["mutCNA"]).read_text().splitlines()[1:]
    chosen = [patient(line) for line in first[:PATIENTS]]
    for name, source in SUBSETS.items():
        lines = (staged / source).read_text().splitlines()
        rows = {patient(line): line for line in lines[1:]}
        (staged / f"Results/Profiles/subset_{name}.csv").write_text(
            "\n".join([lines[0], *(rows[p] for p in chosen)]) + "\n"
        )


def run(staged: Path) -> None:
    subprocess.run(["docker", "build", "--platform", "linux/amd64", "-q", "-t", IMAGE, str(HERE)], check=True)
    subprocess.run(
        [
            "docker", "run", "--rm", "--platform", "linux/amd64", "--network", "none",
            "-e", "PYTHONHASHSEED=0",
            "-v", f"{staged}:/work", "-v", f"{HERE}:/parity:ro",
            IMAGE, "sh", "/parity/run_original.sh",
        ],
        check=True,
    )


def read_cfg(path: Path) -> tuple[dict[str, float], dict[str, float]]:
    """Return the rate parameters and the declared P(node = 1) of a ``.cfg`` file."""
    params: dict[str, float] = {}
    istate: dict[str, float] = {}
    for line in path.read_text().splitlines():
        line = line.strip()
        if line.startswith("$"):
            name, value = re.fullmatch(r"(\$\w+)\s*=\s*([^;]+);", line).groups()
            params[name] = float(value)
        elif ".istate" in line:
            joint = re.fullmatch(r"\[(\w+)\]\.istate\s*=\s*([^\[]+)\[\s*1\s*\]\s*,\s*([^\[]+)\[\s*0\s*\]\s*;", line)
            if joint:
                istate[joint[1]] = float(joint[2])
            else:
                node, value = re.fullmatch(r"(\w+)\.istate\s*=\s*([01])\s*;", line).groups()
                istate[node] = float(value)
    return params, istate


def read_results(path: Path) -> tuple[list[str], dict[str, tuple[int, dict[str, float]]]]:
    """Return the output names and, per patient, the profile number and output probabilities."""
    lines = [line.split() for line in path.read_text().splitlines() if line.strip()]
    header, rows = lines[0], lines[1:]
    outputs = header[3:-1]
    found = {}
    for row in rows:
        if len(row) != len(header):
            raise SystemExit(f"{path.name}: incomplete line for {row[1]}; see the run log")
        found[row[1]] = (int(row[0]), dict(zip(outputs, map(float, row[3:-1]), strict=True)))
    return outputs, found


def extract(staged: Path) -> dict:
    generic, declared = read_cfg(staged / f"{MODEL}.cfg")
    reference: dict = {"commit": COMMIT, "files": FILES, "generic_istate": declared, "cases": {}}
    for case, profiles in CASES.items():
        outputs, results = read_results(staged / f"Results/Simulations/{case}.txt")
        expected = 1 if case == "wt" else PATIENTS
        if len(results) != expected:
            raise SystemExit(f"{case}: {len(results)} result lines, expected {expected}")
        patients = {}
        for patient, (number, probabilities) in sorted(results.items()):
            suffix = case if case == "wt" else f"{case}_{number}"
            params, istate = read_cfg(staged / f"{MODEL}_{suffix}.cfg")
            patients[patient] = {
                "params": {k: v for k, v in params.items() if v != generic[k]},
                "istate": istate,
                "outputs": probabilities,
            }
        reference["cases"][case] = {"profiles": profiles, "outputs": sorted(outputs), "patients": patients}
    return reference


def write_fixtures(staged: Path, reference: Path) -> None:
    FIXTURES.mkdir(parents=True, exist_ok=True)
    for suffix in (".bnd", ".cfg", ".reggraph"):
        shutil.copyfile(staged / f"{MODEL}{suffix}", FIXTURES / f"Fumia2013{suffix}")
    for name in SUBSETS:
        shutil.copyfile(staged / f"Results/Profiles/subset_{name}.csv", FIXTURES / f"Fumia_META_{name}_{PATIENTS}.csv")
    shutil.copyfile(reference, FIXTURES / reference.name)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("workdir", type=Path)
    parser.add_argument("--write-fixtures", action="store_true")
    parser.add_argument("--extract-only", action="store_true", help="Reuse the staged run in WORKDIR")
    args = parser.parse_args()
    original, staged = args.workdir.resolve() / "original", args.workdir.resolve() / "stage"
    if not args.extract_only:
        fetch(original)
        stage(original, staged)
        run(staged)
    reference = args.workdir.resolve() / "reference.json.gz"
    with gzip.GzipFile(reference, "wb", mtime=0) as handle:
        handle.write(json.dumps(extract(staged), sort_keys=True).encode())
    print(f"Wrote {reference}")
    if args.write_fixtures:
        write_fixtures(staged, reference)
        print(f"Updated {FIXTURES}")


if __name__ == "__main__":
    main()
