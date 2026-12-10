"""Cohort runs (spec 04): planning, the cost guard, execution, failures, cancel and resume."""
import json
import threading
import time
from types import SimpleNamespace

import pytest

from PROFILE.services import cohort
from PROFILE.services.cohort import (
    CohortRun,
    estimate_cost,
    plan_cohort,
    read_journal,
    resolve_settings,
)
from PROFILE.services.model import load_model
from PROFILE.services.profiles import build_profile, parse_table
from PROFILE.session_manager import ProfileSession
from tests.test_profile_model import BND, CFG

# Mini model: A input; K constant; X <- A, !B; B <- A,X (dual); Out <- X; Z <- B (no rate parameters).


@pytest.fixture
def model(tmp_path):
    (tmp_path / "m.bnd").write_text(BND)
    (tmp_path / "m.cfg").write_text(CFG.replace("sample_count = 100", "sample_count = 60"))
    return load_model(tmp_path / "m.bnd", tmp_path / "m.cfg")


def prof(model, kind, text, name=None):
    return build_profile(name or kind, kind, parse_table(text.strip().splitlines(keepends=True), kind), model)


@pytest.fixture
def mutants(model):
    # P1 locks X ON, P2 locks X OFF, P3 and P4 lock other nodes, P5 has only NA for X.
    return prof(model, "mutants", ",X,Out\nP1,1,NA\nP2,0,NA\nP3,NA,1\nP4,NA,0\nP5,NA,NA\n")


def plan(model, profiles, **kwargs):
    kwargs.setdefault("outputs", ["Out"])
    outputs = kwargs.pop("outputs")
    return plan_cohort(model, profiles, outputs, **kwargs)


def execute(model, the_plan, directory, run_id="r1", timeout=60):
    run = CohortRun(run_id, "session", model, the_plan, directory)
    run.start()
    run.join(timeout)
    assert not run.active, "the run did not finish"
    return run


@pytest.fixture
def engine(monkeypatch):
    """Record every engine call; ``behaviour(simulation)`` may raise, sleep, or return a result."""
    calls = []
    original = cohort._engine_run
    state = SimpleNamespace(behaviour=None, active=0, peak=0)
    lock = threading.Lock()

    def fake(simulation):
        with lock:
            calls.append(simulation)
            state.active += 1
            state.peak = max(state.peak, state.active)
        try:
            if state.behaviour is not None:
                outcome = state.behaviour(simulation)
                if outcome is not None:
                    return outcome
            return original(simulation)
        finally:
            with lock:
                state.active -= 1

    monkeypatch.setattr(cohort, "_engine_run", fake)
    state.calls = calls
    return state


def patient_of(simulation):
    """Which patient a simulated model belongs to, from what personalization did to it."""
    istate = simulation.network.get_istate()["X"][1]
    locked = float(simulation.param["$u_X"]) == 0 or float(simulation.param["$d_X"]) == 0
    return ("locked_on" if istate == 1 else "locked_off") if locked else "other"


# -- planning ----------------------------------------------------------------


def test_outputs_are_required_distinct_known_and_at_most_ten(model, mutants):
    with pytest.raises(ValueError, match="between 1 and 10 output nodes"):
        plan_cohort(model, [mutants], [])
    with pytest.raises(ValueError, match="between 1 and 10.*Suggested outputs: Out, Z"):
        plan_cohort(model, [mutants], list("ABCDEFGHIJK"))
    with pytest.raises(ValueError, match="distinct"):
        plan(model, [mutants], outputs=["Out", "Out"])
    with pytest.raises(ValueError, match="Unknown output node.*Nope"):
        plan(model, [mutants], outputs=["Nope"])


def test_patient_selection(model, mutants):
    other = prof(model, "init_cond", ",X\nP3,1\nP1,1\nP9,1\n", name="ic")
    chosen, report = plan(model, [mutants, other])
    assert chosen.patients == ("P1", "P3")  # the first profile's order, only patients in both
    assert report.excluded_patients == ["P2", "P4", "P5", "P9"]
    assert any("4 patient(s) are in some selected profile but not in all" in w for w in report.warnings)
    assert plan(model, [mutants], first_n=2)[0].patients == ("P1", "P2")
    assert plan(model, [mutants], patients=["P4", "P2"])[0].patients == ("P2", "P4")
    with pytest.raises(ValueError, match="not present in every selected profile: P2"):
        plan(model, [mutants, other], patients=["P1", "P2"])
    with pytest.raises(ValueError, match="either patients or first_n"):
        plan(model, [mutants], patients=["P1"], first_n=1)
    disjoint = prof(model, "init_cond", ",X\nQ1,1\n", name="q")
    with pytest.raises(ValueError, match="No patient is present in every selected profile"):
        plan(model, [mutants, disjoint])


def test_other_request_errors_are_actionable(model, mutants):
    with pytest.raises(ValueError, match="at least one profile"):
        plan(model, [])
    with pytest.raises(ValueError, match="names patient.*P9"):
        plan(model, [mutants], keep_trajectories=["P9"])
    with pytest.raises(ValueError, match="at most 20"):
        plan(model, [prof(model, "mutants", ",X\n" + "".join(f"Q{i},1\n" for i in range(25)))], keep_trajectories=[f"Q{i}" for i in range(21)])
    with pytest.raises(ValueError, match="workers must be between"):
        plan(model, [mutants], workers=0)
    rates = prof(model, "rates_basic", ",X\nP1,1\n")
    with pytest.raises(ValueError, match="rate_factor is required"):
        plan(model, [rates])


def test_settings_default_to_the_cfg_with_a_seed_of_zero_if_absent(model):
    settings = resolve_settings(model)
    assert (settings.sample_count, settings.max_time, settings.time_tick, settings.seed) == (60, 5.0, 0.1, 0)
    over = resolve_settings(model, sample_count=10, max_time=2, time_tick=0.5, seed=7)
    assert (over.sample_count, over.max_time, over.time_tick, over.seed, over.thread_count) == (10, 2.0, 0.5, 7, 1)
    for bad in ({"sample_count": 0}, {"max_time": -1}, {"time_tick": 9}, {"seed": -1}):
        with pytest.raises(ValueError):
            resolve_settings(model, **bad)
    montagud = load_model("models/Montagud2021_Prostate_Cancer.bnd", "models/Montagud2021_Prostate_Cancer.cfg")
    assert resolve_settings(montagud).seed == 100  # the .cfg seed


def test_cost_guard_is_calibrated_on_fumia_times_100_patients(model):
    fumia = cohort.CohortSettings(sample_count=1000, max_time=20, time_tick=0.01, seed=0)
    reference = estimate_cost(100, fumia, 98)
    assert reference.units == pytest.approx(1.96e10)
    assert not reference.over_threshold and estimate_cost(103, fumia, 98).over_threshold
    assert reference.cpu_seconds == pytest.approx(65, abs=10)  # measured: ~63 s for 100 patients


def test_a_plan_reports_its_cost_and_warnings(model, mutants):
    _, report = plan(model, [mutants], outputs=["A", "Out"])
    assert report.cost.runs == 6 and report.cost.units == 6 * 60 * 50 * 6
    assert report.patients_without_values == ["P5"]
    text = " ".join(report.warnings)
    assert "1 patient(s) have no value that changes the model" in text and "input or constant" in text


# -- running -----------------------------------------------------------------


def test_a_run_simulates_wt_then_every_patient_and_stores_what_it_did(model, mutants, tmp_path):
    chosen, _ = plan(model, [mutants], keep_trajectories=["P2"], seed=3, workers=2)
    run = execute(model, chosen, tmp_path)
    status = run.status()
    assert (status.state, status.total, status.done, status.failed, status.wt_status) == ("completed", 5, 5, 0, "ok")
    assert status.attempts == 1 and status.failures == [] and status.eta_seconds is None

    wt, patients = read_journal(run.journal_path)
    assert wt["status"] == "ok" and set(patients) == {"P1", "P2", "P3", "P4", "P5"}
    assert [patients[p]["index"] for p in ("P1", "P2", "P3", "P4", "P5")] == [0, 1, 2, 3, 4]
    out = {p: r["outputs"]["Out"] for p, r in patients.items()}
    assert out["P1"] > 0.9 and out["P2"] == 0.0  # X locked ON drives Out; locked OFF silences it
    assert 0.0 <= wt["outputs"]["Out"] <= 1.0 and wt["final_time"] == pytest.approx(4.9)
    assert isinstance(wt["th"], float) and patients["P1"]["changes"] == 2
    assert run.trajectory_path(None).is_file() and run.trajectory_path(1).is_file()
    assert not run.trajectory_path(0).exists()  # only the patients the agent asked for
    trajectory = run.trajectory_path(1).read_text().splitlines()
    assert trajectory[0] == "time,Out" and len(trajectory) == 51  # 5 / 0.1 steps + header


def test_the_manifest_records_what_is_needed_to_reproduce_the_run(model, mutants, tmp_path):
    chosen, _ = plan(model, [mutants], sample_count=20, seed=9, workers=1, reset_inputs_to=0.5, first_n=2)
    run = execute(model, chosen, tmp_path)
    manifest = json.loads(run.manifest_path.read_text())
    assert manifest["state"] == "completed" and manifest["model_revision"] == model.revision
    assert manifest["profiles"] == [{"name": "mutants", "kind": "mutants", "hash": mutants.content_hash}]
    assert manifest["outputs"] == ["Out"] and manifest["patients"] == ["P1", "P2"]
    assert manifest["settings"] == {"sample_count": 20, "max_time": 5.0, "time_tick": 0.1, "seed": 9, "thread_count": 1}
    assert manifest["reset_inputs_to"] == 0.5 and manifest["workers"] == 1
    assert set(manifest["engine_versions"]) == {"mcp-biomodelling-servers", "maboss", "cmaboss"}
    assert manifest["attempts"][0]["started_at"] and manifest["attempts"][0]["ended_at"]
    assert manifest["results_journal"] == run.journal_path.name


def test_every_simulation_shares_settings_outputs_and_seed(model, mutants, tmp_path, engine):
    chosen, _ = plan(model, [mutants], sample_count=15, max_time=2, time_tick=0.5, seed=11, workers=3, outputs=["Out", "Z"])
    execute(model, chosen, tmp_path)
    assert len(engine.calls) == 6  # WT + 5 patients
    for simulation in engine.calls:
        assert simulation.param["sample_count"] == 15 and simulation.param["seed_pseudorandom"] == 11
        assert (simulation.param["max_time"], simulation.param["time_tick"]) == (2.0, 0.5)
        assert simulation.param["thread_count"] == 1  # no oversubscription inside the pool
        assert {n for n in simulation.network.names if not simulation.network[n].is_internal} == {"Out", "Z"}
    assert float(model.simulation.param["sample_count"]) == 60  # the generic model is untouched


def test_the_same_seed_gives_the_same_results(model, mutants, tmp_path):
    first = execute(model, plan(model, [mutants], seed=5)[0], tmp_path, "a")
    second = execute(model, plan(model, [mutants], seed=5, workers=1)[0], tmp_path, "b")
    one, two = read_journal(first.journal_path), read_journal(second.journal_path)
    assert one[0]["outputs"] == two[0]["outputs"]
    assert {p: r["outputs"] for p, r in one[1].items()} == {p: r["outputs"] for p, r in two[1].items()}


def test_patients_run_in_parallel_up_to_the_pool_size(model, mutants, tmp_path, engine):
    engine.behaviour = lambda simulation: time.sleep(0.15)
    execute(model, plan(model, [mutants], workers=3)[0], tmp_path)
    assert 2 <= engine.peak <= 3  # WT runs alone first, then patients overlap; never above the pool
    engine.peak = 0
    execute(model, plan(model, [mutants], workers=1)[0], tmp_path, "r2")
    assert engine.peak == 1


# -- failures ----------------------------------------------------------------


def test_a_failed_patient_is_recorded_and_does_not_stop_the_cohort(model, mutants, tmp_path, engine):
    def behaviour(simulation):
        kind = patient_of(simulation)
        if kind == "locked_off" and simulation.network.get_istate()["Out"][1] == 0.5:  # P2 only
            raise RuntimeError("engine exploded")
        return None

    engine.behaviour = behaviour
    run = execute(model, plan(model, [mutants])[0], tmp_path)
    status = run.status()
    assert (status.state, status.done, status.failed, status.pending) == ("completed", 4, 1, 0)
    assert status.failures[0]["patient_id"] == "P2" and "engine exploded" in status.failures[0]["error"]
    _, patients = read_journal(run.journal_path)
    assert patients["P2"]["status"] == "failed" and patients["P2"]["outputs"] is None
    assert patients["P1"]["status"] == "ok" and patients["P3"]["status"] == "ok"


def test_an_engine_failure_keeps_its_diagnostic(model, mutants, tmp_path, engine, tmp_path_factory):
    def behaviour(simulation):
        if patient_of(simulation) == "locked_on":
            return SimpleNamespace(_err=1, error_detail="bad rate in node X", _path=None)
        return None

    engine.behaviour = behaviour
    status = execute(model, plan(model, [mutants], first_n=1)[0], tmp_path).status()
    assert status.failed == 1
    assert status.failures[0]["error"] == "The MaBoSS engine failed."
    assert status.failures[0]["diagnostic"] == "bad rate in node X"


def test_a_failed_wt_reference_stops_the_run_and_resume_retries_it(model, mutants, tmp_path, engine):
    broken = {"on": True}

    def behaviour(simulation):
        if broken["on"] and patient_of(simulation) == "other":
            raise RuntimeError("no WT today")
        return None

    engine.behaviour = behaviour
    chosen, _ = plan(model, [mutants], patients=["P3", "P4"])
    run = execute(model, chosen, tmp_path)
    status = run.status()
    assert status.state == "failed" and status.wt_status == "failed" and "WT reference simulation failed" in status.error
    assert status.done == 0 and len(engine.calls) == 1  # no patient was simulated without a reference
    broken["on"] = False
    run.resume(model, {"mutants": mutants})
    run.join(60)
    assert run.status().state == "completed" and run.status().wt_status == "ok" and run.status().done == 2


# -- cancel and resume ---------------------------------------------------------


def wait_for(predicate, timeout=30):
    deadline = time.monotonic() + timeout
    while time.monotonic() < deadline:
        if predicate():
            return
        time.sleep(0.02)
    raise AssertionError("condition not reached")


def test_cancel_keeps_finished_patients_and_resume_simulates_only_the_rest(model, mutants, tmp_path, engine):
    engine.behaviour = lambda simulation: time.sleep(0.2)
    chosen, _ = plan(model, [mutants], workers=1)
    run = CohortRun("r1", "session", model, chosen, tmp_path)
    run.start()
    wait_for(lambda: run.status().done >= 1)
    run.cancel()
    run.join(30)
    cancelled = run.status()
    assert cancelled.state == "cancelled" and 1 <= cancelled.done < 5 and cancelled.failed == 0
    assert read_journal(run.journal_path)[0]["status"] == "ok"
    calls_before = len(engine.calls)

    engine.behaviour = None
    missing = cancelled.total - cancelled.done
    assert run.resume(model, {"mutants": mutants}) == missing
    run.join(60)
    done = run.status()
    assert (done.state, done.done, done.attempts) == ("completed", 5, 2)
    assert len(engine.calls) - calls_before == missing  # neither WT nor finished patients again
    assert done.elapsed_seconds >= cancelled.elapsed_seconds
    manifest = json.loads(run.manifest_path.read_text())
    assert [a["state"] for a in manifest["attempts"]] == ["cancelled", "completed"]


def test_resume_retries_failed_patients_only(model, mutants, tmp_path, engine):
    engine.behaviour = lambda s: (_ for _ in ()).throw(RuntimeError("flaky")) if patient_of(s) == "locked_off" else None
    run = execute(model, plan(model, [mutants])[0], tmp_path)
    assert run.status().failed == 1
    engine.behaviour = None
    engine.calls.clear()
    assert run.resume(model, {"mutants": mutants}) == 1
    run.join(60)
    assert len(engine.calls) == 1 and patient_of(engine.calls[0]) == "locked_off"
    assert run.status().failed == 0 and run.status().done == 5
    _, patients = read_journal(run.journal_path)
    assert patients["P2"]["status"] == "ok"  # the later record wins over the failure


def test_resume_is_refused_when_nothing_is_missing_or_data_changed(model, mutants, tmp_path):
    run = execute(model, plan(model, [mutants], first_n=1)[0], tmp_path)
    with pytest.raises(ValueError, match="Nothing to resume"):
        run.resume(model, {"mutants": mutants})
    changed = prof(model, "mutants", ",X\nP1,0\n", name="mutants")
    with pytest.raises(ValueError, match="no longer the one this run was started with"):
        run.resume(model, {"mutants": changed})
    with pytest.raises(ValueError, match="no longer the one"):
        run.resume(model, {})


def test_resume_rebuilds_state_from_the_journal(model, mutants, tmp_path):
    run = execute(model, plan(model, [mutants], first_n=3)[0], tmp_path)
    lines = run.journal_path.read_text().splitlines()
    # Simulate a crash: the last patient record is cut short, and so lost.
    run.journal_path.write_text("\n".join(lines[:-1]) + "\n" + lines[-1][: len(lines[-1]) // 2])
    assert run.resume(model, {"mutants": mutants}) == 1
    run.join(60)
    assert run.status().done == 3


def test_a_session_works_on_one_cohort_at_a_time(model, mutants, tmp_path, engine):
    engine.behaviour = lambda simulation: time.sleep(0.2)
    session = ProfileSession("s1")
    first = CohortRun("r1", "s1", model, plan(model, [mutants], workers=1)[0], tmp_path)
    session.add_run(first)
    first.start()
    with pytest.raises(ValueError, match="Cohort run r1 is still running"):
        session.add_run(CohortRun("r2", "s1", model, plan(model, [mutants])[0], tmp_path))
    assert session.get_run(None) is first and session.get_run("r") is first
    with pytest.raises(ValueError, match="No cohort run 'zz'"):
        session.get_run("zz")
    session.cancel_runs(wait=True)
    assert not session.active_runs()
    session.add_run(CohortRun("r2", "s1", model, plan(model, [mutants])[0], tmp_path))
    assert session.get_run(None).run_id == "r2"


def test_runs_leave_no_engine_directories_behind(model, mutants, tmp_path, monkeypatch):
    import tempfile

    # A private temp root: other processes' MaBoSS runs share the system one.
    engine_root = tmp_path / "engine-tmp"
    engine_root.mkdir()
    monkeypatch.setattr(tempfile, "tempdir", str(engine_root))
    execute(model, plan(model, [mutants], workers=2)[0], tmp_path)
    assert list(engine_root.glob("maboss-run-*")) == []
