"""Produce the profile-generation references by running the original R code (spec 11).

    python scripts/profile_parity/generate_profile_reference.py WORKDIR [--write-fixtures]

Needs Docker and network access (the original repository's files and the base
image). The original code runs only inside a container, without network.

``WORKDIR/original`` receives the downloads. ``WORKDIR/study`` holds the run on
the original's TCGA and METABRIC data, ``WORKDIR/fixtures`` the run on the
invented inputs of ``tests/data/profile/omics``; ``--write-fixtures`` copies the
latter's results back as the expected tables of the CI test.
"""
from __future__ import annotations

import argparse
import shutil
import subprocess
from pathlib import Path

from generate_reference import HERE, fetch

FIXTURES = HERE.parents[1] / "tests" / "data" / "profile" / "omics"
IMAGE = "profile-parity:profiles"

NOTEBOOKS = ("Scripts/Profiles/Fumia_META_profiles.Rmd", "Scripts/Profiles/Fumia_TCGA_profiles.Rmd")
MAPPING = "Models/Fumia2013/Fumia_namesToHugo_curated.txt"
FILES = {
    "Scripts/Profiles/Fumia_META_profiles.Rmd": "f4077b1bd8cd60f939d8a8e640b832f9d5e124ae0d33fd50dde6e1d96252b096",
    "Scripts/Profiles/Fumia_TCGA_profiles.Rmd": "1e848294c1b944dd4d5ffcc5c1ee9bd488c0d1dc0be9051ec12e4a6aadb01232",
    MAPPING: "d51963e7bfe15cfa513db6ce5c91b7440e001399889c62eb959254dd3511c624",
    "Data/Common/HUGO_Entrez.txt": "0298e9448afe4fc608c3e910ff998736f16b7981b57065970c91a81fa68c89ba",
    "Data/Common/allAnnotatedVariants.txt": "05d6daea621467af61e760c9b35917c5a4262631f240abd78960b71878bfce5c",
    "Data/Common/2020_pancancer.csv": "05f1852983e05e8d5a466c48c98cb08d728f5984b8f2849dbbab053202e0c075",
    "Data/METABRIC/data_mutations_extended.txt": "712fdf6cea1b5d33ac627b418b12ec6f021e0115f76977ff7ec5e3e3841c4470",
    "Data/TCGA/data_mutations_extended.txt": "99756d3d2bd7e6dcd8cebf9cdf72a1c7f5ea989bc2a43a29e71554e25781db4e",
    "Data/TCGA/data_CNA.txt": "852341757c627a14786d77d0241700a0dc9db672a924fb278525008ea85329c9",
    "Results/Profiles/Fumia_META_mutations.csv": "6fb7a5bf25d5282ce684f4bd64ccc17716e3d72fc4b2245487fc1abeb112833a",
    "Results/Profiles/Fumia_TCGA_mutations.csv": "3ab90fb1ea770c39c25875ea4378390a523577e763242e0340adbd3d95530060",
    "Results/Profiles/Fumia_TCGA_CNA.csv": "6016ec612c8de650bcd613ddea8ab7d51b361e4fc1ba1f6908ed69640058c991",
    "Results/Profiles/Fumia_TCGA_mutCNA.csv": "8c2df691f377db856aec04b03c8cde0f0012dc39ebb60f3b6dda6a3d8d0fd9c0",
}
# Invented input file -> where the TCGA notebook reads it.
INVENTED = {
    "mutations.txt": "Data/TCGA/data_mutations_extended.txt",
    "cna.txt": "Data/TCGA/data_CNA.txt",
    "mapping.txt": MAPPING,
    "oncokb.txt": "Data/Common/allAnnotatedVariants.txt",
    "drivers.csv": "Data/Common/2020_pancancer.csv",
    "symbols.txt": "Data/Common/HUGO_Entrez.txt",
}
EXPECTED = {f"expected_{name}.csv": f"Results/Profiles/Fumia_TCGA_{name}.csv" for name in ("mutations", "CNA", "mutCNA")}


def stage(files: dict[str, Path], directory: Path) -> None:
    """Build the directory layout the notebooks expect, from ``target -> source``."""
    shutil.rmtree(directory, ignore_errors=True)
    (directory / "Results").mkdir(parents=True)  # the notebooks only create Results/Profiles
    for target, source in files.items():
        (directory / target).parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source, directory / target)


def run(directory: Path, *cohorts: str) -> None:
    subprocess.run(
        [
            "docker", "run", "--rm", "--platform", "linux/amd64", "--network", "none",
            "-v", f"{directory}:/work", "-v", f"{HERE}:/parity:ro",
            IMAGE, "Rscript", "/parity/run_profiles.R", *cohorts,
        ],
        check=True,
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("workdir", type=Path)
    parser.add_argument("--write-fixtures", action="store_true")
    parser.add_argument("--fixtures-only", action="store_true", help="Skip the run on the original's data")
    args = parser.parse_args()
    workdir = args.workdir.resolve()
    original = workdir / "original"
    fetch(original, FILES)
    subprocess.run(
        [
            "docker", "build", "--platform", "linux/amd64", "-q", "-t", IMAGE,
            "-f", str(HERE / "Dockerfile.profiles"), str(HERE),
        ],
        check=True,
    )
    if not args.fixtures_only:
        inputs = {n: original / n for n in FILES if not n.startswith("Results/")}
        stage(inputs, workdir / "study")
        run(workdir / "study", "META", "TCGA")

    notebooks = {n: original / n for n in NOTEBOOKS}
    stage({**notebooks, **{target: FIXTURES / name for name, target in INVENTED.items()}}, workdir / "fixtures")
    run(workdir / "fixtures", "TCGA")
    if args.write_fixtures:
        for name, source in EXPECTED.items():
            shutil.copyfile(workdir / "fixtures" / source, FIXTURES / name)
        print(f"Updated {FIXTURES}")


if __name__ == "__main__":
    main()
