"""Treatment screening (spec 06): treatments, planning, execution, failures, cancel/resume and rankings."""
import json
import math
import time

import pytest

from PROFILE.services import screen_results as R
from PROFILE.services.model import load_model
from PROFILE.services.personalize import apply_changes, personalize
from PROFILE.services.treatments import (
    Goal,
    Perturbation,
    ScreenRun,
    Treatment,
    apply_treatment,
    default_name,
    generate_treatments,
    plan_screen,
    read_screen_journal,
    validate_treatments,
)
from PROFILE.session_manager import ProfileSession
from tests.test_profile_cohort import (  # noqa: F401  (fixtures and helpers)
    CohortRun,
    engine,
    model,
    mutants,
    prof,
    wait_for,
)
from tests.test_profile_cohort import (
    plan as cohort_plan,
)

# Mini model: A input; K constant; X <- A, !B; B <- A,X (dual); Out <- X; Z <- B (no rate parameters).
# Profile `mutants`: P1 locks X ON, P2 locks X OFF, P3 locks Out ON, P4 locks Out OFF, P5 has no value.

INHIBIT_X = Treatment("inhibit X", (Perturbation("X", "inhibit"),))
ACTIVATE_X = Treatment("activate X", (Perturbation("X", "activate"),))
INCREASE_OUT = [Goal("Out", "increase")]


def plan(model, profiles, goals=None, **kwargs):  # noqa: F811
    if "treatments" not in kwargs and "candidate_nodes" not in kwargs:
        kwargs["treatments"] = [ACTIVATE_X, INHIBIT_X]
    return plan_screen(model, profiles, INCREASE_OUT if goals is None else goals, **kwargs)


def execute(model, the_plan, directory, screen_id="s1", timeout=60):  # noqa: F811
    screen = ScreenRun(screen_id, "session", model, the_plan, directory)
    screen.start()
    screen.join(timeout)
    assert not screen.active, "the screen did not finish"
    return screen


def who(simulation):
    """(patient, treatment) of a simulated model, from what personalization and the treatment did to it."""
    param = simulation.param
    patient = next(
        (name for name, key, value in (("P1", "$d_X", 0), ("P2", "$u_X", 0), ("P3", "$d_Out", 0), ("P4", "$u_Out", 0))
         if float(param[key]) == value),
        "P5",
    )
    treatment = " + ".join(
        f"{'inhibit' if float(param['$Low_' + n]) == 1 else 'activate'} {n}" for n in simulation.mutations
    )
    return patient, treatment or None


# -- treatments --------------------------------------------------------------


def test_generated_singles_and_pairs(model):  # noqa: F811
    singles = generate_treatments(model, ["X", "B", "X"], "single", "inhibit")
    assert [t.name for t in singles] == ["inhibit X", "inhibit B"]
    assert singles[0].perturbations == (Perturbation("X", "inhibit", 1.0),)
    pairs = generate_treatments(model, ["X", "B", "Out"], "pairs", "activate")
    assert [t.name for t in pairs] == ["activate X + activate B", "activate X + activate Out", "activate B + activate Out"]


def test_a_pair_screen_takes_at_most_twenty_nodes():
    montagud = load_model("models/Montagud2021_Prostate_Cancer.bnd", "models/Montagud2021_Prostate_Cancer.cfg")
    nodes = list(montagud.nodes)
    assert len(generate_treatments(montagud, nodes[:20], "pairs", "inhibit")) == 190
    with pytest.raises(ValueError, match="between 2 and 20 candidate nodes \\(got 21\\).*190 pairs"):
        generate_treatments(montagud, nodes[:21], "pairs", "inhibit")
    with pytest.raises(ValueError, match="between 2 and 20"):
        generate_treatments(montagud, nodes[:1], "pairs", "inhibit")
    assert len(generate_treatments(montagud, nodes[:30], "single", "inhibit")) == 30  # singles are not capped at 20


def test_generation_errors_are_actionable(model):  # noqa: F811
    with pytest.raises(ValueError, match="Unknown candidate node.*Nope"):
        generate_treatments(model, ["X", "Nope"], "single", "inhibit")
    with pytest.raises(ValueError, match="mode must be"):
        generate_treatments(model, ["X"], "triples", "inhibit")
    with pytest.raises(ValueError, match="effect must be"):
        generate_treatments(model, ["X"], "single", "halve")


def test_treatments_are_validated(model):  # noqa: F811
    def check(*treatments):
        validate_treatments(model, list(treatments))

    check(INHIBIT_X, ACTIVATE_X)
    with pytest.raises(ValueError, match="at least one treatment"):
        check()
    with pytest.raises(ValueError, match="unknown node.*Nope"):
        check(Treatment("t", (Perturbation("Nope", "inhibit"),)))
    with pytest.raises(ValueError, match="strength must be 1.0.*partial effects"):
        check(Treatment("t", (Perturbation("X", "inhibit", 0.5),)))
    with pytest.raises(ValueError, match="effect must be"):
        check(Treatment("t", (Perturbation("X", "dim"),)))
    with pytest.raises(ValueError, match="same node twice"):
        check(Treatment("t", (Perturbation("X", "inhibit"), Perturbation("X", "activate"))))
    with pytest.raises(ValueError, match="between 1 and 5 nodes"):
        check(Treatment("t", ()))
    with pytest.raises(ValueError, match="between 1 and 5 nodes"):
        check(Treatment("t", tuple(Perturbation(n, "inhibit") for n in ("A", "K", "X", "B", "Out", "Z"))))
    with pytest.raises(ValueError, match="names must be unique"):
        check(INHIBIT_X, Treatment("inhibit X", (Perturbation("B", "inhibit"),)))
    with pytest.raises(ValueError, match="same nodes the same way"):
        check(INHIBIT_X, Treatment("again", (Perturbation("X", "inhibit"),)))
    with pytest.raises(ValueError, match="cannot be empty"):
        check(Treatment(" ", (Perturbation("X", "inhibit"),)))


def test_default_name_lists_the_perturbations():
    both = (Perturbation("PI3K", "inhibit"), Perturbation("PTEN", "activate"))
    assert default_name(both) == "inhibit PI3K + activate PTEN"


def test_a_treatment_locks_its_nodes_without_touching_the_generic_model(model, mutants):  # noqa: F811
    before = (list(model.simulation.mutations), dict(model.simulation.mutationTypes), dict(model.simulation.param))
    change = personalize(model, "P2", [mutants])  # locks X OFF
    simulation = apply_changes(model, change.changes)
    apply_treatment(simulation, ACTIVATE_X)
    assert simulation.mutations == ["X"] and simulation.network["X"].is_mutant
    assert (float(simulation.param["$Low_X"]), float(simulation.param["$High_X"])) == (0.0, 1.0)  # ON beats the profile's OFF
    assert simulation.network.get_istate()["X"][1] == 1  # starts in the locked state
    apply_treatment(apply_changes(model, change.changes), INHIBIT_X)
    assert (list(model.simulation.mutations), dict(model.simulation.mutationTypes), dict(model.simulation.param)) == before
    assert not model.simulation.network["X"].is_mutant


def test_apply_changes_gives_each_copy_its_own_mutation_list(model):  # noqa: F811
    first, second = apply_changes(model, []), apply_changes(model, [])
    first.mutate("X", "OFF")
    assert second.mutations == [] and model.simulation.mutations == [] and model.simulation.mutationTypes == {}


# -- planning ----------------------------------------------------------------


def test_a_plan_counts_baselines_and_treated_models_and_reports_warnings(model, mutants):  # noqa: F811
    chosen, report = plan(model, [mutants], goals=[Goal("Out", "increase"), Goal("Z", "decrease")], seed=4, sample_count=20)
    assert chosen.patients == ("P1", "P2", "P3", "P4", "P5") and chosen.outputs == ("Out", "Z")
    assert chosen.simulation_count == 5 * 3 and report.cost.runs == 15
    assert report.cost.units == 15 * 20 * 50 * 6
    assert (chosen.settings.seed, chosen.settings.sample_count) == (4, 20)
    assert report.patients_without_values == ["P5"]
    text = " ".join(report.warnings)
    assert "same result as the generic model" in text and "WT" not in text


def test_a_locked_output_is_warned_about(model, mutants):  # noqa: F811
    _, report = plan(model, [mutants], goals=[Goal("Out", "increase")], treatments=[Treatment("lock Out", (Perturbation("Out", "activate"),)), INHIBIT_X])
    assert any("Out is both an objective output and a perturbed node (1 treatment(s))" in w for w in report.warnings)


def test_patient_selection_and_other_request_errors(model, mutants):  # noqa: F811
    assert plan(model, [mutants], first_n=2)[0].patients == ("P1", "P2")
    assert plan(model, [mutants], patients=["P4", "P2"])[0].patients == ("P2", "P4")
    with pytest.raises(ValueError, match="not present in every selected profile: P9"):
        plan(model, [mutants], patients=["P9"])
    with pytest.raises(ValueError, match="either patients or first_n"):
        plan(model, [mutants], patients=["P1"], first_n=1)
    with pytest.raises(ValueError, match="at least one profile"):
        plan(model, [])
    with pytest.raises(ValueError, match="an objective"):
        plan(model, [mutants], goals=[])
    with pytest.raises(ValueError, match="direction must be"):
        plan(model, [mutants], goals=[Goal("Out", "raise")])
    with pytest.raises(ValueError, match="Unknown output node.*Nope"):
        plan(model, [mutants], goals=[Goal("Nope", "increase")])
    with pytest.raises(ValueError, match="distinct"):
        plan(model, [mutants], goals=[Goal("Out", "increase"), Goal("Out", "decrease")])
    with pytest.raises(ValueError, match="either treatments .* or candidate_nodes"):
        plan_screen(model, [mutants], INCREASE_OUT, treatments=[INHIBIT_X], candidate_nodes=["X"])
    with pytest.raises(ValueError, match="either treatments .* or candidate_nodes"):
        plan_screen(model, [mutants], INCREASE_OUT)
    rates = prof(model, "rates_basic", ",X\nP1,1\n")
    with pytest.raises(ValueError, match="rate_factor is required"):
        plan(model, [rates])


def test_candidate_nodes_generate_the_treatments(model, mutants):  # noqa: F811
    chosen, _ = plan_screen(model, [mutants], INCREASE_OUT, candidate_nodes=["X", "B"], mode="pairs", effect="activate")
    assert [t.name for t in chosen.treatments] == ["activate X + activate B"]


# -- running -----------------------------------------------------------------


def test_a_screen_simulates_baselines_first_then_every_treatment(model, mutants, tmp_path, engine):  # noqa: F811
    chosen, _ = plan(model, [mutants], workers=1)
    screen = execute(model, chosen, tmp_path)
    status = screen.status()
    assert (status.state, status.patients, status.treatments) == ("completed", 5, 2)
    assert (status.baselines_done, status.baselines_failed, status.baselines_pending) == (5, 0, 0)
    assert (status.treated_total, status.treated_done, status.treated_failed, status.treated_pending, status.treated_blocked) == (10, 10, 0, 0, 0)
    assert status.attempts == 1 and status.failures == [] and status.eta_seconds is None and status.failed_total == 0

    assert len(engine.calls) == 15
    treatments = [who(c)[1] for c in engine.calls]
    assert treatments[:5] == [None] * 5 and None not in treatments[5:]  # every baseline before any treated model
    patients = [who(c)[0] for c in engine.calls[5:]]
    assert patients == ["P1", "P1", "P2", "P2", "P3", "P3", "P4", "P4", "P5", "P5"]  # patient by patient


def test_every_simulation_shares_settings_seed_and_outputs(model, mutants, tmp_path, engine):  # noqa: F811
    chosen, _ = plan(model, [mutants], goals=[Goal("Out", "increase"), Goal("Z", "decrease")],
                     sample_count=15, max_time=2, time_tick=0.5, seed=11, workers=3)
    execute(model, chosen, tmp_path)
    assert len(engine.calls) == 15
    for simulation in engine.calls:
        assert simulation.param["sample_count"] == 15 and simulation.param["seed_pseudorandom"] == 11
        assert (simulation.param["max_time"], simulation.param["time_tick"], simulation.param["thread_count"]) == (2.0, 0.5, 1)
        assert {n for n in simulation.network.names if not simulation.network[n].is_internal} == {"Out", "Z"}


def test_the_journal_and_manifest_record_what_was_done(model, mutants, tmp_path):  # noqa: F811
    chosen, _ = plan(model, [mutants], first_n=2, sample_count=20, seed=9, workers=1, reset_inputs_to=0.5)
    screen = execute(model, chosen, tmp_path)
    baselines, treated = read_screen_journal(screen.journal_path)
    assert set(baselines) == {"P1", "P2"} and set(treated) == {(p, t) for p in ("P1", "P2") for t in ("activate X", "inhibit X")}
    assert baselines["P1"]["kind"] == "baseline" and baselines["P1"]["treatment"] is None and baselines["P1"]["index"] == 0
    record = treated[("P2", "activate X")]
    assert record["kind"] == "treated" and record["treatment_index"] == 0 and record["index"] == 1
    assert record["status"] == "ok" and set(record["outputs"]) == {"Out"} and record["changes"] >= 1

    manifest = json.loads(screen.manifest_path.read_text())
    assert manifest["screen_id"] == "s1" and manifest["state"] == "completed" and manifest["model_revision"] == model.revision
    assert manifest["profiles"] == [{"name": "mutants", "kind": "mutants", "hash": mutants.content_hash}]
    assert manifest["objective"] == [{"output": "Out", "direction": "increase"}] and manifest["outputs"] == ["Out"]
    assert manifest["treatments"][0] == {"name": "activate X", "perturbations": [{"node": "X", "effect": "activate", "strength": 1.0}]}
    assert manifest["settings"] == {"sample_count": 20, "max_time": 5.0, "time_tick": 0.1, "seed": 9, "thread_count": 1}
    assert manifest["patients"] == ["P1", "P2"] and manifest["reset_inputs_to"] == 0.5 and manifest["workers"] == 1
    assert manifest["source_cohort_run_id"] is None and manifest["results_journal"] == screen.journal_path.name
    assert set(manifest["engine_versions"]) == {"mcp-biomodelling-servers", "maboss", "cmaboss"}


def test_the_same_seed_gives_the_same_results(model, mutants, tmp_path):  # noqa: F811
    one = execute(model, plan(model, [mutants], seed=5)[0], tmp_path, "a")
    two = execute(model, plan(model, [mutants], seed=5, workers=1)[0], tmp_path, "b")
    a, b = read_screen_journal(one.journal_path), read_screen_journal(two.journal_path)
    assert {k: r["outputs"] for k, r in a[0].items()} == {k: r["outputs"] for k, r in b[0].items()}
    assert {k: r["outputs"] for k, r in a[1].items()} == {k: r["outputs"] for k, r in b[1].items()}


def test_the_generic_model_is_untouched_after_a_screen(model, mutants, tmp_path):  # noqa: F811
    before = (list(model.simulation.mutations), dict(model.simulation.mutationTypes), dict(model.simulation.param))
    execute(model, plan(model, [mutants], workers=3)[0], tmp_path)
    assert (list(model.simulation.mutations), dict(model.simulation.mutationTypes), dict(model.simulation.param)) == before


def test_a_screen_reuses_a_cohort_runs_personalization_and_settings(model, mutants, tmp_path):  # noqa: F811
    cohort, _ = cohort_plan(model, [mutants], seed=7, sample_count=25, reset_inputs_to=0.5, first_n=3)
    chosen, _ = plan(model, list(cohort.profiles), patients=list(cohort.patients), reset_inputs_to=cohort.reset_inputs_to,
                     seed=cohort.settings.seed, sample_count=cohort.settings.sample_count, source_cohort_run_id="c1")
    assert chosen.patients == cohort.patients and chosen.settings == cohort.settings and chosen.source_cohort_run_id == "c1"


# -- failures ----------------------------------------------------------------


def test_a_failed_treated_simulation_is_recorded_and_does_not_stop_the_screen(model, mutants, tmp_path, engine):  # noqa: F811
    def behaviour(simulation):
        if who(simulation) == ("P2", "activate X"):
            raise RuntimeError("engine exploded")

    engine.behaviour = behaviour
    screen = execute(model, plan(model, [mutants])[0], tmp_path)
    status = screen.status()
    assert (status.state, status.treated_done, status.treated_failed, status.treated_pending, status.failed_total) == ("completed", 9, 1, 0, 1)
    assert status.failures == [{"patient_id": "P2", "treatment": "activate X", "error": "RuntimeError: engine exploded", "diagnostic": ""}]
    _, treated = read_screen_journal(screen.journal_path)
    assert treated[("P2", "activate X")]["status"] == "failed" and treated[("P2", "inhibit X")]["status"] == "ok"


def test_a_failed_baseline_blocks_that_patients_treatments_and_resume_retries_them(model, mutants, tmp_path, engine):  # noqa: F811
    broken = {"on": True}

    def behaviour(simulation):
        if broken["on"] and who(simulation) == ("P2", None):
            raise RuntimeError("no baseline today")

    engine.behaviour = behaviour
    screen = execute(model, plan(model, [mutants])[0], tmp_path)
    status = screen.status()
    assert (status.state, status.baselines_done, status.baselines_failed) == ("completed", 4, 1)
    assert (status.treated_done, status.treated_blocked, status.treated_pending) == (8, 2, 0)
    assert status.failures[0]["patient_id"] == "P2" and status.failures[0]["treatment"] is None
    assert not [c for c in engine.calls if who(c)[0] == "P2" and who(c)[1]]  # nothing was treated without a baseline

    broken["on"] = False
    engine.calls.clear()
    assert screen.resume(model, {"mutants": mutants}) == 3  # the baseline and its two treatments
    screen.join(60)
    done = screen.status()
    assert (done.state, done.baselines_done, done.treated_done, done.treated_blocked, done.attempts) == ("completed", 5, 10, 0, 2)
    assert len(engine.calls) == 3 and who(engine.calls[0]) == ("P2", None)


def test_a_screen_without_any_baseline_fails_and_simulates_no_treatment(model, mutants, tmp_path, engine):  # noqa: F811
    engine.behaviour = lambda simulation: (_ for _ in ()).throw(RuntimeError("nothing works"))
    screen = execute(model, plan(model, [mutants], first_n=2)[0], tmp_path)
    status = screen.status()
    assert status.state == "failed" and "No untreated baseline simulation succeeded" in status.error and "nothing works" in status.error
    assert len(engine.calls) == 2 and status.treated_done == 0 and status.treated_blocked == 4


# -- cancel and resume -------------------------------------------------------


def test_cancel_keeps_finished_simulations_and_resume_does_only_the_rest(model, mutants, tmp_path, engine):  # noqa: F811
    engine.behaviour = lambda simulation: time.sleep(0.2)
    screen = ScreenRun("s1", "session", model, plan(model, [mutants], workers=1)[0], tmp_path)
    screen.start()
    wait_for(lambda: len(read_screen_journal(screen.journal_path)[0]) >= 1)
    screen.cancel()
    screen.join(30)
    cancelled = screen.status()
    assert cancelled.state == "cancelled" and cancelled.baselines_done >= 1 and cancelled.treated_done == 0
    calls_before = len(engine.calls)

    engine.behaviour = None
    missing = 15 - cancelled.baselines_done
    assert screen.resume(model, {"mutants": mutants}) == missing
    screen.join(60)
    done = screen.status()
    assert (done.state, done.treated_done, done.attempts) == ("completed", 10, 2)
    assert len(engine.calls) - calls_before == missing  # no finished baseline again
    assert done.elapsed_seconds >= cancelled.elapsed_seconds
    assert [a["state"] for a in json.loads(screen.manifest_path.read_text())["attempts"]] == ["cancelled", "completed"]


def test_resume_is_refused_when_nothing_is_missing_or_data_changed(model, mutants, tmp_path):  # noqa: F811
    screen = execute(model, plan(model, [mutants], first_n=1)[0], tmp_path)
    with pytest.raises(ValueError, match="Nothing to resume"):
        screen.resume(model, {"mutants": mutants})
    with pytest.raises(ValueError, match="no longer the one this screen was started with"):
        screen.resume(model, {"mutants": prof(model, "mutants", ",X\nP1,0\n", name="mutants")})
    with pytest.raises(ValueError, match="no longer the one"):
        screen.resume(model, {})


def test_resume_rebuilds_state_from_a_journal_cut_by_a_crash(model, mutants, tmp_path):  # noqa: F811
    screen = execute(model, plan(model, [mutants], first_n=1)[0], tmp_path)
    lines = screen.journal_path.read_text().splitlines()
    screen.journal_path.write_text("\n".join(lines[:-1]) + "\n" + lines[-1][: len(lines[-1]) // 2])
    assert screen.resume(model, {"mutants": mutants}) == 1
    screen.join(60)
    assert screen.status().treated_done == 2


def test_a_session_works_on_one_background_job_at_a_time(model, mutants, tmp_path, engine):  # noqa: F811
    engine.behaviour = lambda simulation: time.sleep(0.2)
    session = ProfileSession("s1")
    screen = ScreenRun("s1", "s1", model, plan(model, [mutants], workers=1)[0], tmp_path)
    session.add_screen(screen)
    screen.start()
    for other, match in (
        (ScreenRun("s2", "s1", model, plan(model, [mutants])[0], tmp_path), "Treatment screen s1 is still running.*get_screen_status.*cancel_screen"),
    ):
        with pytest.raises(ValueError, match=match):
            session.add_screen(other)
    with pytest.raises(ValueError, match="Treatment screen s1 is still running"):
        session.add_run(CohortRun("c1", "s1", model, cohort_plan(model, [mutants])[0], tmp_path))
    assert session.get_screen(None) is screen and session.get_screen("s") is screen
    with pytest.raises(ValueError, match="No treatment screen 'zz'"):
        session.get_screen("zz")
    assert session.active_runs() == [screen]
    session.cancel_runs(wait=True)
    assert not session.active_runs()
    session.add_run(CohortRun("c1", "s1", model, cohort_plan(model, [mutants])[0], tmp_path))  # free again
    assert session.get_run(None).run_id == "c1"


def test_screens_leave_no_engine_directories_behind(model, mutants, tmp_path, monkeypatch):  # noqa: F811
    import tempfile

    # A private temp root: other processes' MaBoSS runs share the system one.
    engine_root = tmp_path / "engine-tmp"
    engine_root.mkdir()
    monkeypatch.setattr(tempfile, "tempdir", str(engine_root))
    execute(model, plan(model, [mutants], workers=2)[0], tmp_path)
    assert list(engine_root.glob("maboss-run-*")) == []


# -- results -----------------------------------------------------------------


@pytest.fixture
def finished(model, mutants, tmp_path):  # noqa: F811
    return execute(model, plan(model, [mutants], seed=3)[0], tmp_path)


def test_the_cohort_ranking_orders_treatments_by_mean_score(finished):
    results = R.load_screen_results(finished)
    ranking = results.ranking()
    assert [(row.rank, row.name) for row in ranking] == [(1, "activate X"), (2, "inhibit X")]
    best, worst = ranking
    # Activating X helps only P2 (X locked OFF): P1 is already ON, P3/P4 fix Out themselves, P5 is already high or not.
    assert best.n == 5 and best.mean_score > 0.1 and best.mean_delta["Out"] == pytest.approx(best.mean_score)
    assert worst.mean_score < -0.1 and 0.0 <= best.fraction_improved <= 1.0
    assert best.mean_outputs["Out"] > worst.mean_outputs["Out"]
    assert (best.failed, best.pending, best.blocked) == (0, 0, 0)


def test_the_objective_direction_flips_the_score(model, mutants, tmp_path):  # noqa: F811
    up = R.load_screen_results(execute(model, plan(model, [mutants], seed=3)[0], tmp_path, "up")).ranking()
    down = R.load_screen_results(
        execute(model, plan(model, [mutants], goals=[Goal("Out", "decrease")], seed=3)[0], tmp_path, "down")
    ).ranking()
    scores_up = {r.name: r.mean_score for r in up}
    scores_down = {r.name: r.mean_score for r in down}
    assert scores_down["inhibit X"] == pytest.approx(-scores_up["inhibit X"]) and scores_down["activate X"] == pytest.approx(-scores_up["activate X"])
    assert down[0].name == "inhibit X"


def test_the_score_is_the_mean_of_the_signed_deltas(model, mutants, tmp_path):  # noqa: F811
    chosen, _ = plan(model, [mutants], goals=[Goal("Out", "increase"), Goal("Z", "decrease")], seed=3)
    results = R.load_screen_results(execute(model, chosen, tmp_path))
    baseline, status, pairs = results.patient_ranking("P2")
    assert status == "ok"
    for pair in pairs:
        expected = (pair.delta["Out"] - pair.delta["Z"]) / 2
        assert pair.score == pytest.approx(expected)
        assert pair.delta["Out"] == pytest.approx(pair.outputs["Out"] - baseline["Out"])


def test_a_treatment_overrides_the_patients_profile(finished):
    baseline, status, pairs = R.load_screen_results(finished).patient_ranking("P2")  # X locked OFF by the profile
    assert status == "ok" and baseline["Out"] < 0.1
    first = pairs[0]
    assert (first.rank, first.name, first.status) == (1, "activate X", "ok")
    assert first.outputs["Out"] > 0.9 and first.score > 0.8  # the treatment wins over the profile's lock
    assert pairs[1].name == "inhibit X" and abs(pairs[1].score) < 0.1  # already locked OFF: nothing to gain


def test_failed_pending_and_blocked_simulations_enter_no_statistic(model, mutants, tmp_path, engine):  # noqa: F811
    engine.behaviour = lambda s: (_ for _ in ()).throw(RuntimeError("flaky")) if who(s) == ("P1", "inhibit X") else None
    # One worker: the journal then follows the plan, so the last two lines are known.
    screen = execute(model, plan(model, [mutants], seed=3, workers=1)[0], tmp_path)
    lines = screen.journal_path.read_text().splitlines()
    screen.journal_path.write_text("\n".join(lines[:-2]) + "\n")  # the last two simulations never finished
    results = R.load_screen_results(screen)
    counts = results.treated_counts()
    assert counts == {"ok": 7, "failed": 1, "pending": 2, "blocked": 0}
    inhibit = next(row for row in results.ranking() if row.name == "inhibit X")
    assert inhibit.n == 5 - 1 - 1 and inhibit.failed == 1 and inhibit.pending == 1
    _, _, pairs = results.patient_ranking("P1")
    failed = next(p for p in pairs if p.name == "inhibit X")
    assert failed.status == "failed" and failed.rank is None and failed.score is None and "flaky" in failed.error
    assert pairs[-1].name == "inhibit X"  # unranked rows come last


def test_a_patient_without_a_baseline_has_no_scores(model, mutants, tmp_path, engine):  # noqa: F811
    engine.behaviour = lambda s: (_ for _ in ()).throw(RuntimeError("nope")) if who(s) == ("P3", None) else None
    results = R.load_screen_results(execute(model, plan(model, [mutants], seed=3)[0], tmp_path))
    baseline, status, pairs = results.patient_ranking("P3")
    assert status == "failed" and all(v is None for v in baseline.values())
    assert [p.status for p in pairs] == ["blocked", "blocked"] and all(p.score is None for p in pairs)
    assert results.baseline_counts() == {"ok": 4, "failed": 1, "pending": 0}
    assert all(row.n == 4 and row.blocked == 1 for row in results.ranking())
    assert math.isclose(sum(results.baseline_mean().values()), results.baseline_mean()["Out"])


def test_min_effect_and_the_noise_floor(finished):
    results = R.load_screen_results(finished)
    strict = {row.name: row.fraction_improved for row in results.ranking(min_effect=0.5)}
    loose = {row.name: row.fraction_improved for row in results.ranking(min_effect=0.0)}
    assert strict["activate X"] <= loose["activate X"] and strict["activate X"] > 0  # only P2 gains more than 0.5
    assert R.noise_floor(5000) == pytest.approx(0.02, abs=1e-3) and R.noise_floor(60) > R.noise_floor(5000)
