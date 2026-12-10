"""Comparison with the original PROFILE (spec 10), shared by the test and the study script.

The reference was produced by the original script (``scripts/profile_parity``).
"""
from __future__ import annotations

import gzip
import json
import math
from pathlib import Path

from PROFILE.services.cohort import CohortRun, plan_cohort, read_journal
from PROFILE.services.model import LoadedModel, load_model
from PROFILE.services.personalize import apply_changes, personalize
from PROFILE.services.profiles import Profile, build_profile, parse_table

DATA = Path(__file__).parent / "data" / "profile"
PROFILE_FILES = {subset: DATA / f"Fumia_META_{subset}_20.csv" for subset in ("mutCNA", "RNA_norm")}
RATE_FACTOR = 100.0
INPUTS_AT = 0.5  # the original script always starts input nodes here
REFERENCE_SAMPLES = 1000  # sample_count of Fumia2013.cfg
RESOLUTION = 0.005  # the original prints probabilities to 3 decimals; SE is 0 at p = 0 or 1


def load_reference(path: Path = DATA / "reference.json.gz") -> dict:
    with gzip.open(path, "rt") as handle:
        return json.load(handle)


def load_generic(directory: Path = DATA) -> LoadedModel:
    return load_model(
        directory / "Fumia2013.bnd",
        directory / "Fumia2013.cfg",
        reggraph_text=(directory / "Fumia2013.reggraph").read_text(),
    )


def load_profiles(model: LoadedModel, kinds: dict[str, str], files: dict[str, Path] = PROFILE_FILES) -> list[Profile]:
    """``kinds`` maps each profile kind of a case to the file it is read from."""
    return [
        build_profile(kind, kind, parse_table(files[subset].read_text().splitlines(keepends=True), kind), model)
        for kind, subset in kinds.items()
    ]


def rate_factor(kinds) -> float | None:
    return RATE_FACTOR if any(kind.startswith("rates") for kind in kinds) else None


def personalized(model: LoadedModel, patient: str, profiles: list[Profile]):
    changes = personalize(
        model, patient, profiles,
        rate_factor=rate_factor(p.kind for p in profiles), reset_inputs_to=INPUTS_AT,
    ).changes
    return apply_changes(model, changes)


def state_mismatches(model: LoadedModel, simulation, reference: dict, record: dict) -> list[str]:
    """Differences between our personalized model and the original's edited ``.cfg``."""
    found = []
    generic = model.simulation
    for name, value in generic.param.items():
        if not name.startswith("$"):
            continue
        expected = record["params"].get(name, float(value))
        ours = float(simulation.param[name])
        if not math.isclose(ours, expected, rel_tol=1e-12, abs_tol=0.0):
            found.append(f"{name}: ours {ours!r}, original {expected!r}")
    lost = set(reference["generic_istate"]) - set(record["istate"])
    found.extend(f"{node}.istate: the original removed its declaration" for node in sorted(lost))
    generic_istate, istate = generic.network.get_istate(), simulation.network.get_istate()
    for node in model.nodes:
        expected = record["istate"].get(node, float(generic_istate[node][1]))
        ours = float(istate[node][1])
        if not math.isclose(ours, expected, abs_tol=1e-12):
            found.append(f"{node}.istate: ours {ours!r}, original {expected!r}")
    return found


def tolerance(ours: float, reference: float, our_samples: int, reference_samples: int = REFERENCE_SAMPLES) -> float:
    """4 standard errors of a difference of two sampled probabilities, plus the print resolution."""
    p = min(max((ours + reference) / 2, 0.0), 1.0)
    return 4 * math.sqrt(p * (1 - p) * (1 / our_samples + 1 / reference_samples)) + RESOLUTION


def simulate(
    model: LoadedModel,
    profiles: list[Profile],
    outputs: list[str],
    directory: Path,
    *,
    patients: list[str] | None = None,
    sample_count: int | None = None,
    workers: int = 4,
) -> dict[str, dict[str, float]]:
    """Run a cohort as the server does; return the output probabilities, ``WT`` included."""
    plan, _ = plan_cohort(
        model, profiles, outputs,
        rate_factor=rate_factor(p.kind for p in profiles), reset_inputs_to=INPUTS_AT,
        patients=patients, sample_count=sample_count, workers=workers,
    )
    directory.mkdir(parents=True, exist_ok=True)
    run = CohortRun("parity", "parity", model, plan, directory)
    run.start()
    run.join()
    wt, records = read_journal(run.journal_path)
    results = {"WT": wt, **records}
    failed = {name: r["error"] for name, r in results.items() if r["status"] != "ok"}
    if failed or len(records) != len(plan.patients):
        raise RuntimeError(f"Cohort did not complete: {failed or run.error}")
    return {name: record["outputs"] for name, record in results.items()}
