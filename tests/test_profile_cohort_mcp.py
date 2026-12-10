"""Protocol-level tests for run_cohort, get_cohort_status, cancel_cohort_run and resume_cohort_run."""
import time

import pytest

from PROFILE.services import cohort
from tests.test_profile_mcp import (  # noqa: F401  (fixtures)
    call,
    clean_sessions,
    error_text,
    files,
    session,
)

MUTANTS = ",X,Out\nP1,1,NA\nP2,0,NA\nP3,NA,1\nP4,NA,0\n"


@pytest.fixture
def sid(files):  # noqa: F811
    sid = session("cohort")
    assert not call("load_model", {"session_id": sid, **files}).is_error
    load(sid, "muts", "mutants", MUTANTS)
    return sid


def load(sid, name, kind, csv):
    result = call("load_profile", {"session_id": sid, "name": name, "kind": kind, "csv_text": csv})
    assert not result.is_error, result.content


def start(sid, **arguments):
    return call("run_cohort", {"session_id": sid, "profiles": ["muts"], "outputs": ["Out"], **arguments})


def wait_until(sid, states=("completed", "cancelled", "failed"), timeout=60):
    deadline = time.monotonic() + timeout
    while time.monotonic() < deadline:
        data = call("get_cohort_status", {"session_id": sid}).structured_content
        if data["state"] in states:
            return data
        time.sleep(0.05)
    raise AssertionError("the run did not reach " + str(states))


@pytest.fixture
def slow(monkeypatch):
    original = cohort._engine_run

    def run(simulation):
        time.sleep(0.25)
        return original(simulation)

    monkeypatch.setattr(cohort, "_engine_run", run)


def test_run_cohort_starts_in_the_background_and_reports_the_plan(sid):
    result = start(sid, sample_count=30, seed=4, workers=2, keep_trajectories=["P1"])
    assert not result.is_error, result.content
    data = result.structured_content
    assert data["server"] == "PROFILE" and data["state"] == "running" and len(data["cohort_run_id"]) == 12
    assert data["patient_count"] == 4 and data["outputs"] == ["Out"] and data["trajectories_kept"] == ["P1"]
    assert data["settings"] == {"sample_count": 30, "max_time": 5.0, "time_tick": 0.1, "seed": 4,
                                "thread_count": 1, "workers": 2}
    assert data["cost"]["runs"] == 5 and data["cost"]["cost_units"] == 5 * 30 * 50 * 6
    assert data["cost"]["threshold_units"] == cohort.COST_THRESHOLD
    assert [p["name"] for p in data["profiles"]] == ["muts"] and data["excluded_patients"]["total"] == 0
    assert data["manifest_file"].endswith("_manifest.json") and data["journal_file"].endswith("_results.jsonl")
    text = result.content[0].text
    assert "started in the background" in text and "NEXT STEP: call get_cohort_status" in text


def test_status_follows_the_run_to_completion(sid):
    start(sid, sample_count=30)
    final = wait_until(sid)
    assert (final["state"], final["wt_status"], final["total"], final["done"], final["failed"], final["pending"]) == (
        "completed", "ok", 4, 4, 0, 0)
    assert final["eta_seconds"] is None and final["attempts"] == 1 and final["failures"] == []
    text = call("get_cohort_status", {"session_id": sid}).content[0].text
    assert "completed" in text and "4 done, 0 failed, 0 pending of 4" in text
    listed = call("list_generated_files", {"session_id": sid}).structured_content
    names = [f["name"] for f in listed["files"]]
    assert any(n.endswith("_manifest.json") for n in names) and any(n.endswith("_results.jsonl") for n in names)
    assert any("_trajectory_wt.csv" in n for n in names)


def test_status_reports_progress_and_a_time_estimate_while_running(sid, slow):
    start(sid, sample_count=30, workers=1)
    data = wait_until(sid, states=("running",))
    deadline = time.monotonic() + 30
    while data["done"] < 1 and time.monotonic() < deadline:
        data = call("get_cohort_status", {"session_id": sid}).structured_content
        time.sleep(0.05)
    assert data["state"] == "running" and 1 <= data["done"] < 4 and data["pending"] == data["total"] - data["done"]
    assert data["eta_seconds"] is not None and data["eta_seconds"] > 0
    assert "left" in call("get_cohort_status", {"session_id": sid}).content[0].text
    call("cancel_cohort_run", {"session_id": sid})


def test_cancel_and_resume_through_the_tools(sid, slow):
    run_id = start(sid, sample_count=30, workers=1).structured_content["cohort_run_id"]
    deadline = time.monotonic() + 30
    while call("get_cohort_status", {"session_id": sid}).structured_content["done"] < 1:
        assert time.monotonic() < deadline
        time.sleep(0.05)
    cancelled = call("cancel_cohort_run", {"session_id": sid, "cohort_run_id": run_id})
    data = cancelled.structured_content
    assert data["state"] == "cancelled" and 1 <= data["done"] < 4 and "resume_cohort_run" in cancelled.content[0].text
    resumed = call("resume_cohort_run", {"session_id": sid, "cohort_run_id": run_id})
    assert not resumed.is_error, resumed.content
    assert resumed.content[0].text.startswith(f"Resumed: {data['pending']} simulation(s) to do.")
    final = wait_until(sid)
    assert (final["state"], final["done"], final["attempts"]) == ("completed", 4, 2)
    assert "Nothing to resume" in error_text(call("resume_cohort_run", {"session_id": sid}))


def test_the_cost_guard_refuses_with_the_estimate_unless_confirmed(sid, monkeypatch):
    monkeypatch.setattr(cohort, "COST_THRESHOLD", 1000.0)
    refused = error_text(start(sid, sample_count=30))
    assert "5 models" in refused and "estimated cost 4.50e+04, above the limit 1.0e+03" in refused
    assert "confirm_large_run=true" in refused and "first_n" in refused
    names = [f["name"] for f in call("list_generated_files", {"session_id": sid}).structured_content["files"]]
    assert not any(n.startswith("cohort_") for n in names)  # nothing was started
    accepted = start(sid, sample_count=30, confirm_large_run=True)
    assert not accepted.is_error and accepted.structured_content["cost"]["threshold_units"] == 1000.0
    wait_until(sid)


def test_one_cohort_at_a_time_and_files_are_protected_while_it_runs(sid, slow):
    start(sid, sample_count=30, workers=1)
    assert "still running" in error_text(start(sid, sample_count=30))
    assert "still writing results" in error_text(call("clean_generated_files", {"session_id": sid}))
    assert "still running" in error_text(call("resume_cohort_run", {"session_id": sid}))
    call("cancel_cohort_run", {"session_id": sid})
    assert not call("clean_generated_files", {"session_id": sid}).is_error
    assert "deleted" in call("delete_session", {"session_id": sid}).content[0].text


def test_deleting_a_session_stops_its_run(sid, slow):
    start(sid, sample_count=30, workers=1)
    assert "deleted" in call("delete_session", {"session_id": sid}).content[0].text
    assert call("list_sessions").structured_content["count"] == 0


def test_request_errors_are_actionable(sid):
    assert call("run_cohort", {"session_id": sid, "profiles": ["muts"], "outputs": []}).is_error
    assert call("run_cohort", {"session_id": sid, "profiles": ["muts"], "outputs": list("ABCDEFGHIJK")}).is_error
    assert "Unknown output node" in error_text(start(sid, outputs=["Nope"]))
    assert "No profile named 'nope'" in error_text(start(sid, profiles=["nope"]))
    assert "rate_factor is required" in error_text(_with_rates(sid))
    assert "either patients or first_n" in error_text(start(sid, patients=["P1"], first_n=1))
    assert "names patient" in error_text(start(sid, keep_trajectories=["P9"]))
    assert start(sid, workers=10_000).is_error and start(sid, sample_count=0).is_error
    assert "No cohort run in this session" in error_text(call("get_cohort_status", {"session_id": sid}))
    other = session()
    assert "No model loaded" in error_text(call("run_cohort", {"session_id": other, "profiles": ["x"], "outputs": ["Out"]}))


def _with_rates(sid):
    load(sid, "rates", "rates_basic", ",X\nP1,1\n")
    return call("run_cohort", {"session_id": sid, "profiles": ["rates"], "outputs": ["Out"]})


def test_an_unknown_run_id_lists_the_known_ones(sid):
    run_id = start(sid, sample_count=30).structured_content["cohort_run_id"]
    wait_until(sid)
    assert run_id in error_text(call("get_cohort_status", {"session_id": sid, "cohort_run_id": "nope"}))
    assert call("get_cohort_status", {"session_id": sid, "cohort_run_id": run_id[:5]}).structured_content["cohort_run_id"] == run_id


def test_excluded_patients_and_patients_without_values_are_reported(sid):
    load(sid, "init", "init_cond", ",X\nP2,1\nP3,1\nP9,1\n")
    data = call("run_cohort", {"session_id": sid, "profiles": ["muts", "init"], "outputs": ["Out"],
                               "sample_count": 30}).structured_content
    assert data["patient_count"] == 2
    assert data["excluded_patients"]["names"] == ["P1", "P4", "P9"]
    assert any("left out" in w for w in data["warnings"])
    wait_until(sid)
