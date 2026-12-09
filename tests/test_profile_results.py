"""Cohort results and analysis (spec 05): tables, summaries, group tests, plots and exports."""
import math
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
from scipy import stats

from PROFILE.services import cohort, plots
from PROFILE.services import results as R
from PROFILE.services.cohort import CohortRun, plan_cohort
from tests.test_profile_cohort import (  # noqa: F401  (fixtures and helpers)
    execute,
    model,
    prof,
)

PNG = b"\x89PNG\r\n\x1a\n"
MUTANTS = ",X,Out\nP1,1,NA\nP2,0,NA\nP3,NA,1\nP4,NA,0\n"


@pytest.fixture
def finished(model, tmp_path):  # noqa: F811
    the_plan, _ = plan_cohort(
        model, [prof(model, "mutants", MUTANTS)], ["Out", "Z"], sample_count=40, workers=2,
        keep_trajectories=["P1"], keep_states=True,
    )
    return R.load_results(execute(model, the_plan, tmp_path))


def synthetic(values, wt=None, outputs=("Out",)):
    """Results with given finished values, for exercising the statistics without a simulation."""
    patients = [f"S{i}" for i in range(len(values))]
    columns = {"status": ["ok"] * len(values)}
    for k, output in enumerate(outputs):
        columns[output] = [v[k] if isinstance(v, tuple) else v for v in values]
        columns[f"delta_{output}"] = [math.nan] * len(values)
    frame = pd.DataFrame(columns, index=pd.Index(patients, name="patient_id"))
    wt_record = None if wt is None else {"outputs": dict(zip(outputs, wt, strict=True)), "status": "ok"}
    return R.CohortResults(run=SimpleNamespace(run_id="syn"), state="completed", outputs=list(outputs), wt=wt_record,
                           wt_status="pending" if wt is None else "ok", frame=frame)


# -- the results table -------------------------------------------------------


def test_the_table_has_the_wt_reference_and_deltas(finished):
    wt, records = cohort.read_journal(finished.run.journal_path)
    assert finished.state == "completed" and finished.wt_status == "ok"
    assert finished.counts() == {"total": 4, "ok": 4, "failed": 0, "pending": 0}
    assert list(finished.frame.index) == ["P1", "P2", "P3", "P4"]
    for patient, record in records.items():
        for output in ("Out", "Z"):
            assert finished.frame.loc[patient, output] == record["outputs"][output]
            assert finished.frame.loc[patient, f"delta_{output}"] == pytest.approx(
                record["outputs"][output] - wt["outputs"][output])
        assert finished.frame.loc[patient, "th"] == record["th"]
    assert finished.wt_value("Out") == wt["outputs"]["Out"]
    # P1 locks X on, P2 locks it off: Out follows X, so they must differ and straddle WT.
    assert finished.frame.loc["P1", "Out"] > finished.wt_value("Out") > finished.frame.loc["P2", "Out"]


def test_an_unstarted_run_has_only_pending_patients(model, tmp_path):  # noqa: F811
    the_plan, _ = plan_cohort(model, [prof(model, "mutants", MUTANTS)], ["Out"])
    results = R.load_results(CohortRun("r0", "session", model, the_plan, tmp_path))
    assert results.counts() == {"total": 4, "ok": 0, "failed": 0, "pending": 4}
    assert results.wt is None and results.wt_status == "pending" and results.wt_value("Out") is None
    assert results.frame["delta_Out"].isna().all()
    assert all(s.stats.n == 0 and s.highest == [] for s in R.summarize(results))
    table = R.results_table(results)
    assert list(table["patient_id"]) == ["WT", "P1", "P2", "P3", "P4"] and set(table["status"]) == {"pending"}


def test_failed_patients_keep_their_error_and_enter_no_statistic(model, tmp_path, monkeypatch):  # noqa: F811
    original = cohort._engine_run

    def run(simulation):
        if float(simulation.param["$u_X"]) == 0:  # P2: X locked OFF
            raise RuntimeError("engine exploded")
        return original(simulation)

    monkeypatch.setattr(cohort, "_engine_run", run)
    the_plan, _ = plan_cohort(model, [prof(model, "mutants", MUTANTS)], ["Out"], sample_count=20, workers=1)
    results = R.load_results(execute(model, the_plan, tmp_path))
    assert results.counts() == {"total": 4, "ok": 3, "failed": 1, "pending": 0}
    row = results.frame.loc["P2"]
    assert row["status"] == "failed" and ("engine exploded" in row["error"] or "MaBoSS engine failed" in row["error"])
    assert math.isnan(row["Out"]) and math.isnan(row["delta_Out"])
    summary = R.summarize(results)[0]
    assert summary.stats.n == 3 and "P2" not in [p for p, _ in summary.highest + summary.lowest]


# -- summary and pages -------------------------------------------------------


def test_describe_uses_the_sample_standard_deviation():
    d = R.describe([1.0, 2.0, 3.0, 4.0, math.nan])
    assert (d.n, d.mean, d.median, d.minimum, d.maximum) == (4, 2.5, 2.5, 1.0, 4.0)
    assert d.sd == pytest.approx(np.std([1, 2, 3, 4], ddof=1))
    assert R.describe([5.0]).sd is None and R.describe([]).n == 0 and R.describe([]).mean is None


def test_summary_lists_the_five_highest_and_lowest_patients():
    results = synthetic([i / 10 for i in range(8)], wt=[0.5])
    summary = R.summarize(results)[0]
    assert summary.wt == 0.5 and summary.stats.n == 8
    assert [p for p, _ in summary.highest] == ["S7", "S6", "S5", "S4", "S3"]
    assert [p for p, _ in summary.lowest] == ["S0", "S1", "S2", "S3", "S4"]


def test_pages_sort_by_patient_or_by_a_column_and_put_unfinished_rows_last(finished):
    frame, total = R.page(finished, offset=0, limit=2)
    assert total == 4 and list(frame.index) == ["P1", "P2"]
    assert list(R.page(finished, offset=2, limit=10)[0].index) == ["P3", "P4"]
    assert list(R.page(finished, offset=0, limit=4, descending=True)[0].index) == ["P4", "P3", "P2", "P1"]
    by_out = R.page(finished, offset=0, limit=4, sort_by="Out", descending=True)[0]
    assert list(by_out["Out"]) == sorted(finished.frame["Out"], reverse=True)
    with pytest.raises(ValueError, match="Cannot sort by 'nope'.*delta_Out"):
        R.page(finished, offset=0, limit=1, sort_by="nope")
    unfinished = synthetic([0.2, 0.8])
    unfinished.frame.loc["S0", ["status", "Out"]] = ["pending", math.nan]
    assert list(R.page(unfinished, offset=0, limit=2, sort_by="Out")[0].index) == ["S1", "S0"]


def test_trajectories_are_thinned_to_a_hundred_points(finished, tmp_path):
    times, series, total = R.trajectory_points(finished.run.trajectory_path(0), ["Out", "Z"])
    assert total == 50 and len(times) == 50 and len(series["Out"]) == 50
    long = pd.DataFrame({"time": np.arange(1000) / 10, "Out": np.linspace(0, 1, 1000)})
    path = tmp_path / "long.csv"
    long.to_csv(path, index=False)
    times, series, total = R.trajectory_points(path, ["Out"])
    assert total == 1000 and len(times) == R.TRAJECTORY_POINTS == len(series["Out"])
    assert times[0] == 0.0 and times[-1] == 99.9  # the end points are kept


# -- clinical data and groups ------------------------------------------------


def clinical(text, group="subtype", id_column=None):
    return R.parse_clinical(text.strip().splitlines(), group, id_column)


def test_the_clinical_table_is_reduced_to_ids_and_groups():
    c = clinical("id,age,subtype\nP1,50,A\nP2,60,B\nP3,70,NA\nP4,40,\n")
    assert (c.id_column, c.group_column, c.rows) == ("id", "subtype", 4)
    assert c.groups == {"P1": "A", "P2": "B"} and c.without_group == {"P3", "P4"}
    assert clinical("age,pid,subtype\n50,P1,A\n", id_column="pid").groups == {"P1": "A"}
    assert clinical("id,subtype\n\nP1,A\n\n").rows == 1  # blank lines are skipped


@pytest.mark.parametrize(
    ("text", "kwargs", "message"),
    [
        ("", {}, "is empty"),
        ("id,x\nP1,A\n", {}, "group_column 'subtype' is not a column.*'id', 'x'"),
        ("id,subtype\nP1,A\n", {"id_column": "pid"}, "id_column 'pid' is not a column"),
        ("id,subtype\nP1,A\nP1,B\n", {}, "Duplicate patient ID.*'P1'"),
        ("id,subtype\nP1,A,extra\n", {}, "Line 2.*3 fields"),
        ("id,subtype\n,A\n", {}, "empty patient ID"),
    ],
)
def test_clinical_errors_say_what_to_fix(text, kwargs, message):
    with pytest.raises(ValueError, match=message):
        clinical(text, **kwargs)


def test_a_continuous_column_is_refused_with_advice():
    rows = "".join(f"P{i},{i}.5\n" for i in range(25))
    with pytest.raises(ValueError, match="25 distinct values.*at most 20.*bin it"):
        clinical("id,subtype\n" + rows)


def test_grouping_reports_who_was_left_out(finished):
    c = clinical("id,subtype\nP1,A\nP2,A\nP3,B\nP4,NA\nP9,B\n")
    grouping = R.assign_groups(finished, c)
    assert grouping.groups == {"A": ["P1", "P2"], "B": ["P3"]}
    assert grouping.no_group == ["P4"] and grouping.no_clinical_row == [] and grouping.clinical_rows_outside_cohort == 1
    missing = R.assign_groups(finished, clinical("id,subtype\nP1,A\n"))
    assert missing.no_clinical_row == ["P2", "P3", "P4"]


def test_two_groups_use_mann_whitney_and_match_scipy():
    results = synthetic([0.1, 0.2, 0.3, 0.4, 0.5, 0.6], wt=[0.35])
    c = clinical("id,g\nS0,lo\nS1,lo\nS2,lo\nS3,hi\nS4,hi\nS5,hi\n", "g")
    comparison = R.compare_groups(results, c)
    test = comparison.outputs[0].test
    assert comparison.test_name == test.name == "mann_whitney_u"
    # Groups are taken in name order ("hi" before "lo"); U counts the first group's wins: 9 of 9.
    assert test.statistic == 9.0 and test.p_value == pytest.approx(0.1)  # the exact 3 v 3 result
    expected = stats.mannwhitneyu([0.4, 0.5, 0.6], [0.1, 0.2, 0.3], alternative="two-sided")
    assert (test.statistic, test.p_value) == (expected.statistic, expected.pvalue)
    per = comparison.outputs[0].per_group
    assert list(per) == ["hi", "lo"] and per["lo"].mean == pytest.approx(0.2) and per["hi"].n == 3
    assert comparison.outputs[0].wt == 0.35


def test_three_groups_use_kruskal_wallis_and_match_scipy():
    values = [0.1, 0.15, 0.2, 0.5, 0.55, 0.6, 0.9, 0.95, 0.85]
    results = synthetic(values)
    c = clinical("id,g\n" + "".join(f"S{i},{'abc'[i // 3]}\n" for i in range(9)), "g")
    test = R.compare_groups(results, c).outputs[0].test
    expected = stats.kruskal(values[:3], values[3:6], values[6:])
    assert test.name == "kruskal_wallis"
    assert test.statistic == pytest.approx(expected.statistic) and test.p_value == pytest.approx(expected.pvalue)


def test_identical_values_give_no_test_instead_of_an_error():
    results = synthetic([0.5] * 6)
    c = clinical("id,g\n" + "".join(f"S{i},{'ab'[i % 2]}\n" for i in range(6)), "g")
    test = R.compare_groups(results, c).outputs[0].test
    assert test.p_value is None and test.statistic is None and "identical" in test.note


def test_comparison_warns_about_small_groups_multiple_outputs_and_left_out_patients():
    results = synthetic([(0.1, 0.9), (0.2, 0.8), (0.3, 0.7), (0.9, 0.1)], outputs=("Out", "Z"))
    results.frame.loc["S3", "status"] = "failed"
    c = clinical("id,g\nS0,a\nS1,a\nS2,b\nS3,b\nS9,b\n", "g")
    comparison = R.compare_groups(results, c)
    text = " ".join(comparison.warnings)
    assert "Small group(s)" in text and "a (n=2)" in text and "b (n=1)" in text
    assert "not adjusted for comparing 2 outputs" in text and "1 patient(s) have not finished" in text
    assert [o.output for o in comparison.outputs] == ["Out", "Z"]


def test_comparing_needs_two_groups_with_finished_patients(finished):
    with pytest.raises(ValueError, match=r"Need at least two groups.*found: 'A' \(2\)"):
        R.compare_groups(finished, clinical("id,g\nP1,A\nP2,A\n", "g"))
    with pytest.raises(ValueError, match="found: none"):
        R.compare_groups(finished, clinical("id,g\nQ1,A\nQ2,B\n", "g"))


# -- exports -----------------------------------------------------------------


def test_the_csv_export_has_wt_first_and_deltas(finished, tmp_path):
    path = tmp_path / "out.csv"
    assert R.export_csv(finished, path) == 5
    table = pd.read_csv(path)
    assert list(table.columns) == ["patient_id", "status", "Out", "Z", "delta_Out", "delta_Z", "th"]
    assert list(table["patient_id"]) == ["WT", "P1", "P2", "P3", "P4"] and set(table["status"]) == {"ok"}
    assert table.loc[0, "Out"] == finished.wt_value("Out") and math.isnan(table.loc[0, "delta_Out"])
    assert table.loc[1, "delta_Out"] == pytest.approx(table.loc[1, "Out"] - table.loc[0, "Out"])
    assert not list(tmp_path.glob(".*.tmp"))


def test_the_profile_txt_export_follows_the_original_format(finished, tmp_path):
    path = tmp_path / "results.txt"
    assert R.export_profile_txt(finished, path) == 5
    lines = path.read_text().splitlines()
    assert lines[0].split("\t") == ["n_profile", "Patient_ID", "Time", "Out", "Z", "TH"]
    rows = [line.split("\t") for line in lines[1:]]
    assert [(r[0], r[1]) for r in rows] == [("0", "WT"), ("1", "P1"), ("2", "P2"), ("3", "P3"), ("4", "P4")]
    assert all(len(r) == 6 and float(r[2]) == pytest.approx(4.9) for r in rows)  # the last time point
    assert float(rows[1][3]) == finished.frame.loc["P1", "Out"] and float(rows[0][5]) == finished.wt["th"]
    # The original R reader takes this with read.table(header = TRUE, sep = "\t").
    assert len(pd.read_csv(path, sep="\t")) == 5


def test_profile_txt_numbers_patients_by_position_and_skips_failures(finished, tmp_path):
    finished.frame.loc["P2", "status"] = "failed"
    finished.records["P2"] = {**finished.records["P2"], "status": "failed"}
    path = tmp_path / "results.txt"
    assert R.export_profile_txt(finished, path) == 4
    rows = [line.split("\t")[:2] for line in path.read_text().splitlines()[1:]]
    assert rows == [["0", "WT"], ["1", "P1"], ["3", "P3"], ["4", "P4"]]  # P3 keeps number 3


def test_state_probabilities_need_keep_states_and_sum_to_one(finished, model, tmp_path):  # noqa: F811
    table = R.state_table(finished)
    assert list(table["patient_id"]) == ["WT", "P1", "P2", "P3", "P4"]
    assert table["patient_id"].tolist()[0] == "WT" and table.columns[1] == "<nil>"
    assert np.allclose(table.drop(columns="patient_id").sum(axis=1), 1.0, atol=1e-6)
    assert R.export_state_probabilities(finished, tmp_path / "s.csv") == 5
    plain_plan, _ = plan_cohort(model, [prof(model, "mutants", MUTANTS)], ["Out"], sample_count=20)
    (tmp_path / "plain").mkdir()
    plain = R.load_results(execute(model, plain_plan, tmp_path / "plain"))
    with pytest.raises(ValueError, match="keep_states=true"):
        R.state_table(plain)


# -- plots -------------------------------------------------------------------


def test_the_distribution_plot_is_a_png_with_one_panel_per_output(finished):
    figure = plots.plot_distribution(finished)
    assert figure.png.startswith(PNG) and figure.outputs == ["Out", "Z"] and figure.patients == 4 and figure.groups == {}
    assert plots.plot_distribution(finished, outputs=["Z"]).outputs == ["Z"]


def test_the_grouped_distribution_plot_names_the_groups(finished):
    grouping = R.assign_groups(finished, clinical("id,g\nP1,A\nP2,A\nP3,B\nP4,B\n", "g"))
    figure = plots.plot_distribution(finished, grouping)
    assert figure.png.startswith(PNG) and figure.groups == {"A": 2, "B": 2}


def test_the_heatmap_is_a_png_and_is_limited_to_200_patients(finished):
    figure = plots.plot_heatmap(finished)
    assert figure.png.startswith(PNG) and figure.patients == 4
    assert plots.plot_heatmap(finished, patients=["P3", "P1"]).patients == 2
    with pytest.raises(ValueError, match="No finished result for patient.*P9"):
        plots.plot_heatmap(finished, patients=["P9"])
    big = synthetic([0.5] * 201)
    with pytest.raises(ValueError, match="at most 200 patients.*201 finished"):
        plots.plot_heatmap(big)
    assert plots.plot_heatmap(synthetic([i / 200 for i in range(200)], wt=[0.5])).patients == 200


def test_a_plot_needs_a_finished_patient(model, tmp_path):  # noqa: F811
    the_plan, _ = plan_cohort(model, [prof(model, "mutants", MUTANTS)], ["Out"])
    empty = R.load_results(CohortRun("r0", "session", model, the_plan, tmp_path))
    for draw in (plots.plot_distribution, plots.plot_heatmap):
        with pytest.raises(ValueError, match="nothing to plot"):
            draw(empty)


def test_plots_are_reproducible(finished):
    assert plots.plot_distribution(finished).png == plots.plot_distribution(finished).png


def test_more_than_eight_groups_cannot_be_plotted_but_can_be_compared():
    results = synthetic([i / 20 for i in range(18)])
    c = clinical("id,g\n" + "".join(f"S{i},g{i // 2}\n" for i in range(18)), "g")  # nine groups of two
    grouping = R.assign_groups(results, c)
    with pytest.raises(ValueError, match="At most 8 groups.*found 9.*merge small categories"):
        plots.plot_distribution(results, grouping)
    assert plots.plot_heatmap(results, grouping).png.startswith(PNG)  # heatmap rows are not limited by group
    assert len(R.compare_groups(results, c).outputs[0].per_group) == 9
