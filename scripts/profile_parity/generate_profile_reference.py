"""Produce the profile-generation references by running the original R code (spec 11).

    python scripts/profile_parity/generate_profile_reference.py WORKDIR [--write-fixtures]

Needs Docker and network access (the original repository's files and the base
image). The original code runs only inside a container, without network.

``WORKDIR/original`` receives the downloads. ``WORKDIR/study`` holds the run on
the original's TCGA and METABRIC data, ``WORKDIR/fixtures`` the run on the
invented inputs of ``tests/data/profile/omics``; ``--write-fixtures`` copies the
latter's results back as the expected tables of the CI test.

RNA (step 2): ``WORKDIR/study_rna`` holds the run of the original RNA functions
on the TCGA normal-tissue matrix (the only real RNA data the repository ships),
alone and as two halves scored one against the other; ``WORKDIR/fixtures_rna``
the run on the invented inputs of ``tests/data/profile/rna``.
"""
from __future__ import annotations

import argparse
import shutil
import subprocess
from pathlib import Path

from generate_reference import HERE, fetch

FIXTURES = HERE.parents[1] / "tests" / "data" / "profile" / "omics"
RNA_FIXTURES = HERE.parents[1] / "tests" / "data" / "profile" / "rna"
NORMALS = "Data/TCGA/data_RNA_Seq_v2_expression_median_normals.txt"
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
    NORMALS: "6619e6d3013bda401af649167a113c71a2132183a4913cdfa15a6543e3e671d7",
    "Results/Profiles/Fumia_META_mutations.csv": "6fb7a5bf25d5282ce684f4bd64ccc17716e3d72fc4b2245487fc1abeb112833a",
    "Results/Profiles/Fumia_TCGA_mutations.csv": "3ab90fb1ea770c39c25875ea4378390a523577e763242e0340adbd3d95530060",
    "Results/Profiles/Fumia_TCGA_CNA.csv": "6016ec612c8de650bcd613ddea8ab7d51b361e4fc1ba1f6908ed69640058c991",
    "Results/Profiles/Fumia_TCGA_mutCNA.csv": "8c2df691f377db856aec04b03c8cde0f0012dc39ebb60f3b6dda6a3d8d0fd9c0",
    # Published METABRIC RNA profiles, for the extra check of compare_rna.py --metabric.
    "Results/Profiles/Fumia_META_RNA_norm.csv": "389e2a7749e297674b8ebae68bef10edb058d983f90e28e7d8bc35ed9fd109d0",
    "Results/Profiles/Fumia_META_RNA.csv": "ac5d4b37924f99eaa1652eb1c0fbd4b7799e434dede0e166c8b2b1cec0d2057a",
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
# RNA cases: name -> (expression, reference or "-", transform), paths inside the staged directory.
RNA_STUDY = {
    "normals": ("inputs/normals.txt", "-", "log2p1"),
    "normals_halves": ("inputs/normals_odd.txt", "inputs/normals_even.txt", "log2p1"),
}
RNA_FIXTURE_CASES = {
    "self": ("inputs/expression.txt", "-", "none"),
    "reference_log": ("inputs/expression.txt", "inputs/reference.txt", "log2p1"),
}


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


def split_samples(source: Path, odd: Path, even: Path) -> None:
    """Write the gene columns with every other sample: 1st, 3rd, ... and 2nd, 4th, ..."""
    lines = source.read_text().splitlines()
    for target, start in ((odd, 0), (even, 1)):
        with target.open("w") as handle:
            for line in lines:
                cells = line.split("\t")
                handle.write("\t".join(cells[:2] + cells[2 + start::2]) + "\n")


def run_rna(directory: Path, cases: dict[str, tuple[str, str, str]]) -> None:
    arguments = [item for case, inputs in cases.items() for item in (case, *inputs)]
    subprocess.run(
        [
            "docker", "run", "--rm", "--platform", "linux/amd64", "--network", "none",
            "-v", f"{directory}:/work", "-v", f"{HERE}:/parity:ro",
            IMAGE, "Rscript", "/parity/run_rna.R", *arguments,
        ],
        check=True,
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("workdir", type=Path)
    parser.add_argument("--write-fixtures", action="store_true")
    parser.add_argument("--fixtures-only", action="store_true", help="Skip the run on the original's data")
    parser.add_argument("--rna-only", action="store_true", help="Only the RNA runs (step 2)")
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
    notebooks = {n: original / n for n in NOTEBOOKS}
    if not args.fixtures_only and not args.rna_only:
        inputs = {n: original / n for n in FILES if not n.startswith("Results/")}
        stage(inputs, workdir / "study")
        run(workdir / "study", "META", "TCGA")
    if not args.rna_only:
        stage({**notebooks, **{target: FIXTURES / name for name, target in INVENTED.items()}}, workdir / "fixtures")
        run(workdir / "fixtures", "TCGA")
        if args.write_fixtures:
            for name, source in EXPECTED.items():
                shutil.copyfile(workdir / "fixtures" / source, FIXTURES / name)
            print(f"Updated {FIXTURES}")

    # RNA (step 2)
    hugo = {"Data/Common/HUGO_Entrez.txt": original / "Data/Common/HUGO_Entrez.txt"}
    if not args.fixtures_only:
        study = workdir / "study_rna"
        stage({**notebooks, **hugo, "inputs/normals.txt": original / NORMALS}, study)
        split_samples(study / "inputs/normals.txt", study / "inputs/normals_odd.txt", study / "inputs/normals_even.txt")
        run_rna(study, RNA_STUDY)
    invented = {
        "Data/Common/HUGO_Entrez.txt": RNA_FIXTURES / "symbols.txt",
        "inputs/expression.txt": RNA_FIXTURES / "expression.txt",
        "inputs/reference.txt": RNA_FIXTURES / "reference.txt",
    }
    stage({**notebooks, **invented}, workdir / "fixtures_rna")
    run_rna(workdir / "fixtures_rna", RNA_FIXTURE_CASES)
    if args.write_fixtures:
        for case in RNA_FIXTURE_CASES:
            for table in ("criteria", "norm", "bin"):
                shutil.copyfile(
                    workdir / "fixtures_rna" / "Results/RNA" / f"{case}_{table}.csv",
                    RNA_FIXTURES / f"expected_{case}_{table}.csv",
                )
        print(f"Updated {RNA_FIXTURES}")


if __name__ == "__main__":
    main()
