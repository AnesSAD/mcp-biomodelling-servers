"""Parity with the original sysbio-curie/PROFILE on Fumia2013 (spec 10).

The reference in ``tests/data/profile`` was produced by the original script; see
the README there and ``docs/profile-parity.md``.
"""
import pytest

from PROFILE.services.cohort import execute_simulation, resolve_settings
from PROFILE.services.treatments import Perturbation, Treatment, apply_treatment
from PROFILE.session_manager import session_manager
from tests.profile_parity_support import (
    DATA,
    load_generic,
    load_profiles,
    load_reference,
    personalized,
    simulate,
    state_mismatches,
    tolerance,
)
from tests.test_profile_handoffs import (  # noqa: F401  (fixtures)
    clean_maboss_sessions,
    export_generic,
    maboss_session,
    mcall,
    ok,
)
from tests.test_profile_mcp import (  # noqa: F401  (fixtures)
    call,
    clean_sessions,
    session,
)

REFERENCE = load_reference()
CASES = REFERENCE["cases"]
WT = CASES["wt"]["patients"]["WT"]["outputs"]
SIMULATED_PATIENTS = 5
SAMPLES = 500


@pytest.fixture(scope="module")
def model():
    return load_generic()


def furthest_from_wt(case: str, count: int) -> list[str]:
    """The patients whose reference outputs differ most from WT: where an error would show."""
    patients = CASES[case]["patients"]
    distance = {p: max(abs(r["outputs"][name] - WT[name]) for name in WT) for p, r in patients.items()}
    return sorted(patients, key=lambda p: (-distance[p], p))[:count]


def outside_tolerance(found: dict, expected: dict, samples: int) -> list[str]:
    return [
        f"{patient} {name}: ours {found[patient][name]:.4f}, original {value:.4f}"
        for patient, outputs in expected.items()
        for name, value in outputs.items()
        if abs(found[patient][name] - value) > tolerance(found[patient][name], value, samples)
    ]


@pytest.mark.parametrize("case", CASES)
def test_personalized_models_equal_the_originals(model, case):
    entry = CASES[case]
    profiles = load_profiles(model, entry["profiles"])
    assert len(entry["patients"]) == (1 if case == "wt" else 20)
    for patient, record in entry["patients"].items():
        simulation = personalized(model, patient, profiles)
        assert state_mismatches(model, simulation, REFERENCE, record) == [], patient


@pytest.mark.parametrize("case", [case for case in CASES if case != "wt"])
def test_simulated_probabilities_agree_with_the_original(model, case, tmp_path):
    entry = CASES[case]
    patients = furthest_from_wt(case, SIMULATED_PATIENTS)
    found = simulate(
        model, load_profiles(model, entry["profiles"]), entry["outputs"], tmp_path,
        patients=patients, sample_count=SAMPLES,
    )
    expected = {"WT": WT, **{p: entry["patients"][p]["outputs"] for p in patients}}
    assert outside_tolerance(found, expected, SAMPLES) == []


def test_a_model_handed_over_by_maboss_is_personalized_like_the_original():
    msid = maboss_session()
    ok(mcall("build_simulation", session_id=msid, bnd_path=str(DATA / "Fumia2013.bnd"),
             cfg_path=str(DATA / "Fumia2013.cfg")))
    sid = session()
    ok(call("import_maboss_handoff", {
        "session_id": sid,
        "manifest_path": export_generic(msid, biological_context="pan-cancer"),
        "reggraph_path": str(DATA / "Fumia2013.reggraph"),
    }))
    model = session_manager.get_session(sid).model
    entry = CASES["all_methods"]
    profiles = load_profiles(model, entry["profiles"])
    for patient, record in entry["patients"].items():
        simulation = personalized(model, patient, profiles)
        assert state_mismatches(model, simulation, REFERENCE, record) == [], patient


def test_locking_a_rate_at_zero_equals_a_maboss_mutation(model):
    """Spec 03: ``mutants`` sets ``$u_X``/``$d_X`` to 0; treatments use pyMaBoSS ``mutate``."""
    profiles = load_profiles(model, CASES["mutants"]["profiles"])
    outputs = tuple(CASES["mutants"]["outputs"])
    settings = resolve_settings(model, sample_count=1000)
    for patient in furthest_from_wt("mutants", 3):
        values = profiles[0].frame.loc[patient].dropna()
        mutated = personalized(model, patient, [])
        apply_treatment(mutated, Treatment("profile", tuple(
            Perturbation(node, "activate" if value else "inhibit") for node, value in values.items()
        )))
        locked = execute_simulation(personalized(model, patient, profiles), outputs, settings)["outputs"]
        other = execute_simulation(mutated, outputs, settings)["outputs"]
        assert outside_tolerance({patient: locked}, {patient: other}, 1000) == []
