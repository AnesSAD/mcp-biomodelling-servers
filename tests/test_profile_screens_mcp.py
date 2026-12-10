"""Protocol-level tests for screen_treatments, get_screen_status, cancel_screen, resume_screen and get_screen_results."""
import time

import pytest

from PROFILE.services import cohort
from tests.test_profile_cohort_mcp import MUTANTS, load
from tests.test_profile_cohort_mcp import wait_until as wait_for_cohort
from tests.test_profile_mcp import (  # noqa: F401  (fixtures)
    call,
    clean_sessions,
    error_text,
    files,
    session,
)

OBJECTIVE = [{"output": "Out", "direction": "increase"}]
TREATMENTS = [
    {"perturbations": [{"node": "X", "effect": "activate"}]},
    {"name": "block X", "perturbations": [{"node": "X", "effect": "inhibit"}]},
]


@pytest.fixture
def sid(files):  # noqa: F811
    sid = session("screens")
    assert not call("load_model", {"session_id": sid, **files}).is_error
    load(sid, "muts", "mutants", MUTANTS)
    return sid


def start(sid, **arguments):
    arguments = {"session_id": sid, "profiles": ["muts"], "objective": OBJECTIVE, "treatments": TREATMENTS,
                 "sample_count": 30, "seed": 3, **arguments}
    return call("screen_treatments", arguments)


def wait_until(sid, states=("completed", "cancelled", "failed"), timeout=60):
    deadline = time.monotonic() + timeout
    while time.monotonic() < deadline:
        data = call("get_screen_status", {"session_id": sid}).structured_content
        if data["state"] in states:
            return data
        time.sleep(0.05)
    raise AssertionError("the screen did not reach " + str(states))


@pytest.fixture
def slow(monkeypatch):
    original = cohort._engine_run

    def run(simulation):
        time.sleep(0.25)
        return original(simulation)

    monkeypatch.setattr(cohort, "_engine_run", run)


@pytest.fixture
def done(sid):
    assert not start(sid).is_error
    assert wait_until(sid)["state"] == "completed"
    return sid


def results(sid, **arguments):
    return call("get_screen_results", {"session_id": sid, **arguments})


# -- start and status --------------------------------------------------------


def test_screen_treatments_starts_in_the_background_and_reports_the_plan(sid):
    result = start(sid, workers=2)
    assert not result.is_error, result.content
    data = result.structured_content
    assert data["server"] == "PROFILE" and data["state"] == "running" and len(data["screen_id"]) == 12
    assert data["patient_count"] == 4 and data["treatment_count"] == 2 and data["source_cohort_run_id"] is None
    assert data["objective"] == [{"output": "Out", "direction": "increase"}]
    assert [t["name"] for t in data["treatments"]] == ["activate X", "block X"]  # a missing name is generated
    assert data["treatments"][0]["perturbations"] == [{"node": "X", "effect": "activate", "strength": 1.0}]
    assert data["settings"] == {"sample_count": 30, "max_time": 5.0, "time_tick": 0.1, "seed": 3, "thread_count": 1, "workers": 2}
    assert data["cost"]["runs"] == 4 * 3 and data["cost"]["cost_units"] == 12 * 30 * 50 * 6
    assert [p["name"] for p in data["profiles"]] == ["muts"] and data["excluded_patients"]["total"] == 0
    assert data["manifest_file"].endswith("_manifest.json") and "screen_" in data["journal_file"]
    text = result.content[0].text
    assert "started in the background" in text and "increase Out" in text and "model predictions" in text
    assert "NEXT STEP: call get_screen_status" in text
    wait_until(sid)


def test_status_follows_the_screen_to_completion(sid):
    start(sid)
    final = wait_until(sid)
    assert final["baselines"] == {"done": 4, "failed": 0, "pending": 0}
    assert final["treated"] == {"total": 8, "done": 8, "failed": 0, "pending": 0, "blocked": 0}
    assert (final["patients"], final["treatments"], final["attempts"], final["failed_total"]) == (4, 2, 1, 0)
    assert final["eta_seconds"] is None and final["failures"] == []
    text = call("get_screen_status", {"session_id": sid}).content[0].text
    assert "4 done, 0 failed, 0 pending of 4" in text and "8 done, 0 failed, 0 pending of 8" in text
    assert "NEXT STEP: call get_screen_results" in text
    names = [f["name"] for f in call("list_generated_files", {"session_id": sid}).structured_content["files"]]
    assert any(n.startswith("screen_") and n.endswith("_manifest.json") for n in names)
    assert any(n.startswith("screen_") and n.endswith("_results.jsonl") for n in names)


def test_status_reports_progress_and_a_time_estimate_while_running(sid, slow):
    start(sid, workers=1)
    deadline = time.monotonic() + 30
    data = call("get_screen_status", {"session_id": sid}).structured_content
    while data["baselines"]["done"] < 1 and time.monotonic() < deadline:
        time.sleep(0.05)
        data = call("get_screen_status", {"session_id": sid}).structured_content
    assert data["state"] == "running" and data["baselines"]["done"] >= 1
    assert data["eta_seconds"] is not None and data["eta_seconds"] > 0
    assert "left" in call("get_screen_status", {"session_id": sid}).content[0].text
    call("cancel_screen", {"session_id": sid})


def test_cancel_and_resume_through_the_tools(sid, slow):
    screen_id = start(sid, workers=1).structured_content["screen_id"]
    deadline = time.monotonic() + 30
    while call("get_screen_status", {"session_id": sid}).structured_content["baselines"]["done"] < 1:
        assert time.monotonic() < deadline
        time.sleep(0.05)
    cancelled = call("cancel_screen", {"session_id": sid, "screen_id": screen_id})
    data = cancelled.structured_content
    assert data["state"] == "cancelled" and "resume_screen" in cancelled.content[0].text
    done_before = data["baselines"]["done"] + data["treated"]["done"]
    resumed = call("resume_screen", {"session_id": sid, "screen_id": screen_id})
    assert not resumed.is_error, resumed.content
    assert resumed.content[0].text.startswith(f"Resumed: {12 - done_before} simulation(s) to do.")
    final = wait_until(sid)
    assert (final["state"], final["treated"]["done"], final["attempts"]) == ("completed", 8, 2)
    assert "Nothing to resume" in error_text(call("resume_screen", {"session_id": sid}))


def test_the_cost_guard_refuses_with_the_estimate_unless_confirmed(sid, monkeypatch):
    monkeypatch.setattr(cohort, "COST_THRESHOLD", 1000.0)
    refused = error_text(start(sid))
    assert "12 models (4 patients x (2 treatments + 1 baseline))" in refused
    assert "estimated cost 1.08e+05, above the limit 1.0e+03" in refused and "confirm_large_run=true" in refused
    names = [f["name"] for f in call("list_generated_files", {"session_id": sid}).structured_content["files"]]
    assert not any(n.startswith("screen_") for n in names)  # nothing was started
    assert not start(sid, confirm_large_run=True).is_error
    wait_until(sid)


def test_candidate_nodes_generate_singles_and_pairs(sid):
    data = start(sid, treatments=None, candidate_nodes=["X", "B", "Out"], mode="pairs", effect="inhibit",
                 first_n=2).structured_content
    assert data["treatment_count"] == 3 and data["patient_count"] == 2
    assert data["treatments"][0]["name"] == "inhibit X + inhibit B"
    wait_until(sid)
    singles = start(sid, treatments=None, candidate_nodes=["X", "B"], first_n=1).structured_content
    assert [t["name"] for t in singles["treatments"]] == ["inhibit X", "inhibit B"]
    wait_until(sid)


def test_a_screen_can_reuse_a_cohort_run(sid):
    load(sid, "init", "init_cond", ",B\nP1,0.2\nP2,0.2\nP3,0.2\nP4,0.2\n")
    run = call("run_cohort", {"session_id": sid, "profiles": ["muts", "init"], "outputs": ["Out"], "sample_count": 25,
                              "seed": 8, "max_time": 3, "first_n": 3}).structured_content
    wait_for_cohort(sid)
    data = call("screen_treatments", {"session_id": sid, "cohort_run_id": run["cohort_run_id"], "objective": OBJECTIVE,
                                     "treatments": TREATMENTS}).structured_content
    assert data["source_cohort_run_id"] == run["cohort_run_id"] and data["patient_count"] == 3
    assert [p["name"] for p in data["profiles"]] == ["muts", "init"]
    assert data["settings"]["sample_count"] == 25 and data["settings"]["seed"] == 8 and data["settings"]["max_time"] == 3.0
    wait_until(sid)
    narrowed = call("screen_treatments", {"session_id": sid, "cohort_run_id": run["cohort_run_id"][:6], "objective": OBJECTIVE,
                                         "treatments": TREATMENTS, "first_n": 1, "seed": 1}).structured_content
    assert narrowed["patient_count"] == 1 and narrowed["settings"]["seed"] == 1 and narrowed["settings"]["sample_count"] == 25
    wait_until(sid)
    with_clash = call("screen_treatments", {"session_id": sid, "cohort_run_id": run["cohort_run_id"], "profiles": ["muts"],
                                           "objective": OBJECTIVE, "treatments": TREATMENTS})
    assert "reuses that run's profiles" in error_text(with_clash)
    outside = call("screen_treatments", {"session_id": sid, "cohort_run_id": run["cohort_run_id"], "patients": ["P4"],
                                        "objective": OBJECTIVE, "treatments": TREATMENTS})
    assert "not in cohort run" in error_text(outside) and "P4" in error_text(outside)


def test_one_background_job_at_a_time_and_files_are_protected_while_it_runs(sid, slow):
    start(sid, workers=1)
    assert "Treatment screen" in error_text(start(sid)) and "get_screen_status" in error_text(start(sid))
    assert "still running" in error_text(call("run_cohort", {"session_id": sid, "profiles": ["muts"], "outputs": ["Out"]}))
    assert "Treatment screen" in error_text(call("clean_generated_files", {"session_id": sid}))
    assert "still running" in error_text(call("resume_screen", {"session_id": sid}))
    call("cancel_screen", {"session_id": sid})
    assert not call("clean_generated_files", {"session_id": sid}).is_error
    assert "deleted" in call("delete_session", {"session_id": sid}).content[0].text


def test_deleting_a_session_stops_its_screen(sid, slow):
    start(sid, workers=1)
    assert "deleted" in call("delete_session", {"session_id": sid}).content[0].text
    assert call("list_sessions").structured_content["count"] == 0


def test_request_errors_are_actionable(sid):
    assert "Give either treatments" in error_text(start(sid, treatments=None))
    assert "Give either treatments" in error_text(start(sid, candidate_nodes=["X"]))
    assert "strength must be 1.0" in error_text(start(sid, treatments=[{"perturbations": [{"node": "X", "effect": "inhibit", "strength": 0.5}]}]))
    assert "unknown node" in error_text(start(sid, treatments=[{"perturbations": [{"node": "Nope", "effect": "inhibit"}]}]))
    assert "Unknown output node" in error_text(start(sid, objective=[{"output": "Nope", "direction": "increase"}]))
    assert "No profile named 'nope'" in error_text(start(sid, profiles=["nope"]))
    assert "Give profiles" in error_text(start(sid, profiles=None))
    assert "names must be unique" in error_text(start(sid, treatments=[TREATMENTS[1], {"name": "block X", "perturbations": [{"node": "B", "effect": "inhibit"}]}]))
    assert "between 2 and 20" in error_text(start(sid, treatments=None, candidate_nodes=["X"], mode="pairs"))
    assert "either patients or first_n" in error_text(start(sid, patients=["P1"], first_n=1))
    # Rejected by the input schema, before any handler runs:
    for bad in ({"objective": []}, {"objective": [{"output": "Out", "direction": "up"}]}, {"treatments": []},
                {"treatments": [{"perturbations": []}]}, {"treatments": [{"perturbations": [{"node": "X", "effect": "dim"}]}]},
                {"treatments": [{"perturbations": [{"node": "X", "effect": "inhibit", "strenght": 1}]}]},
                {"mode": "triples"}, {"workers": 0}, {"sample_count": 0}):
        assert start(sid, **bad).is_error, bad
    assert "No treatment screen in this session" in error_text(call("get_screen_status", {"session_id": sid}))
    other = session()
    assert "No model loaded" in error_text(call("screen_treatments", {"session_id": other, "profiles": ["x"], "objective": OBJECTIVE,
                                                                      "treatments": TREATMENTS}))


def test_a_locked_output_is_warned_about(sid):
    data = start(sid, treatments=[{"perturbations": [{"node": "Out", "effect": "activate"}]}]).structured_content
    assert any("both an objective output and a perturbed node" in w for w in data["warnings"])
    wait_until(sid)


def test_an_unknown_screen_id_lists_the_known_ones(sid):
    screen_id = start(sid).structured_content["screen_id"]
    wait_until(sid)
    assert screen_id in error_text(call("get_screen_status", {"session_id": sid, "screen_id": "nope"}))
    assert call("get_screen_status", {"session_id": sid, "screen_id": screen_id[:5]}).structured_content["screen_id"] == screen_id


# -- results -----------------------------------------------------------------


def test_the_cohort_view_ranks_treatments(done):
    result = results(done)
    assert not result.is_error, result.content
    data = result.structured_content
    assert (data["view"], data["state"], data["patients"], data["treatments"]) == ("cohort", "completed", 4, 2)
    assert data["pairs"] == [] and data["patient_id"] is None and data["total_rows"] == 2
    assert [(r["rank"], r["treatment"]) for r in data["ranking"]] == [(1, "activate X"), (2, "block X")]
    best = data["ranking"][0]
    assert best["n"] == 4 and best["mean_score"] > 0.1 and set(best["mean_delta"]) == {"Out"}
    assert best["perturbations"] == [{"node": "X", "effect": "activate", "strength": 1.0}]
    assert data["baselines"] == {"done": 4, "failed": 0, "pending": 0}
    assert data["treated"] == {"total": 8, "done": 8, "failed": 0, "pending": 0, "blocked": 0}
    assert set(data["baseline_mean"]) == {"Out"} and data["min_effect"] == 0.0
    assert data["noise_floor"] == pytest.approx((2 / 30) ** 0.5)
    text = result.content[0].text
    assert "1. activate X: mean score +" in text and "2. block X: mean score -" in text
    assert "model predictions" in text and "sampling noise" in text and "NEXT STEP" in text


def test_the_patient_view_ranks_every_treatment_for_one_patient(done):
    result = results(done, view="patient", patient_id="P2")  # X locked OFF by the profile
    assert not result.is_error, result.content
    data = result.structured_content
    assert (data["view"], data["patient_id"], data["patient_baseline_status"]) == ("patient", "P2", "ok")
    assert data["ranking"] == [] and data["patient_baseline"]["Out"] < 0.2
    first, second = data["pairs"]
    assert (first["rank"], first["treatment"], first["status"]) == (1, "activate X", "ok")
    assert first["outputs"]["Out"] > 0.8 and first["delta"]["Out"] > 0.6 and first["score"] == pytest.approx(first["delta"]["Out"])
    assert second["treatment"] == "block X" and second["rank"] == 2
    assert "Patient 'P2'" in result.content[0].text and "1. activate X: score +" in result.content[0].text


def test_results_are_paged_and_bounded(done):
    page = results(done, limit=1, offset=1).structured_content
    assert [r["treatment"] for r in page["ranking"]] == ["block X"] and page["offset"] == 1 and page["total_rows"] == 2
    first = results(done, limit=1)
    assert "More rows: call again with offset=1" in first.content[0].text
    assert results(done, limit=101).is_error and results(done, offset=-1).is_error


def test_min_effect_changes_the_fraction_improved_only(done):
    loose = results(done).structured_content["ranking"][0]
    strict = results(done, min_effect=0.5).structured_content
    assert strict["min_effect"] == 0.5
    row = strict["ranking"][0]
    assert row["mean_score"] == loose["mean_score"] and 0 < row["fraction_improved"] <= loose["fraction_improved"]


def test_result_errors_are_actionable(done):
    assert "needs patient_id" in error_text(results(done, view="patient"))
    assert "not in this screen" in error_text(results(done, view="patient", patient_id="P9"))
    assert results(done, view="other").is_error
    other = session()
    assert "No treatment screen in this session" in error_text(call("get_screen_results", {"session_id": other}))


def test_results_work_while_the_screen_is_running_and_say_they_are_partial(sid, slow):
    start(sid, workers=1)
    deadline = time.monotonic() + 30
    while call("get_screen_status", {"session_id": sid}).structured_content["baselines"]["done"] < 1:
        assert time.monotonic() < deadline
        time.sleep(0.05)
    data = results(sid).structured_content
    assert data["state"] == "running" and data["treated"]["pending"] > 0
    assert all(r["rank"] is None and r["n"] == 0 for r in data["ranking"])  # no treated simulation finished yet
    assert any("Partial" in n for n in data["notes"])
    call("cancel_screen", {"session_id": sid})
