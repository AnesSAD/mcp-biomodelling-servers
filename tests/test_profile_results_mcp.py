"""Protocol-level tests for get_cohort_results, compare_groups, plot_cohort and export_cohort_results."""
import asyncio
import base64
import time
from pathlib import Path

import pandas as pd
import pytest
from mcp import Client

from PROFILE import server as profile_server
from PROFILE.services import cohort
from tests.test_profile_cohort_mcp import MUTANTS, load, wait_until
from tests.test_profile_mcp import (  # noqa: F401  (fixtures)
    call,
    clean_sessions,
    error_text,
    files,
    session,
)

PNG = b"\x89PNG\r\n\x1a\n"
CLINICAL = "id,subtype\nP1,A\nP2,A\nP3,B\nP4,B\n"


@pytest.fixture
def sid(files):  # noqa: F811
    sid = session("results")
    assert not call("load_model", {"session_id": sid, **files}).is_error
    load(sid, "muts", "mutants", MUTANTS)
    return sid


@pytest.fixture
def done(sid):
    """A finished run of four patients with one kept trajectory and the state table."""
    started = call(
        "run_cohort",
        {"session_id": sid, "profiles": ["muts"], "outputs": ["Out", "Z"], "sample_count": 30, "seed": 3,
         "keep_trajectories": ["P1"], "keep_states": True},
    )
    assert not started.is_error, started.content
    assert wait_until(sid)["state"] == "completed"
    return sid


def results(sid, **arguments):
    return call("get_cohort_results", {"session_id": sid, **arguments})


def test_summary_is_the_default_view(done):
    result = results(done)
    assert not result.is_error, result.content
    data = result.structured_content
    assert (data["view"], data["state"], data["wt_status"]) == ("summary", "completed", "ok")
    assert data["counts"] == {"total": 4, "ok": 4, "failed": 0, "pending": 0} and data["outputs"] == ["Out", "Z"]
    assert data["rows"] == [] and data["trajectory"] is None and set(data["wt"]) == {"Out", "Z"}
    out = data["summary"][0]
    assert out["output"] == "Out" and out["n"] == 4 and out["wt"] == data["wt"]["Out"]
    assert len(out["highest"]) == 4 and len(out["lowest"]) == 4  # fewer than five patients: all of them
    assert out["minimum"] <= out["median"] <= out["maximum"] and out["sd"] is not None
    text = result.content[0].text
    assert "4 finished, 0 failed, 0 pending of 4" in text and "P(output ON) at the last time point" in text
    assert "highest:" in text and "NEXT STEP" in text


def test_pages_are_bounded_and_sortable(done):
    data = results(done, view="page", limit=2, sort_by="Out", descending=True).structured_content
    assert (data["offset"], data["limit"], data["total_rows"], data["sort_by"], data["descending"]) == (0, 2, 4, "Out", True)
    assert len(data["rows"]) == 2 and data["summary"] == []
    values = [r["outputs"]["Out"] for r in data["rows"]]
    assert values == sorted(values, reverse=True)
    row = data["rows"][0]
    assert row["status"] == "ok" and row["delta_vs_wt"]["Out"] == pytest.approx(row["outputs"]["Out"] - data["wt"]["Out"])
    assert row["entropy"] is not None and row["error"] is None
    second = results(done, view="page", offset=2, limit=2).structured_content
    assert [r["patient_id"] for r in second["rows"]] == ["P3", "P4"]
    text = results(done, view="page", limit=2).content[0].text
    assert "rows 1-2 of 4" in text and "NEXT STEP: call again with offset=2" in text
    assert "no rows at offset 9" in results(done, view="page", offset=9).content[0].text


def test_page_limits_and_sort_errors(done):
    assert results(done, view="page", limit=101).is_error
    assert results(done, view="page", limit=0).is_error
    assert "Cannot sort by 'nope'" in error_text(results(done, view="page", sort_by="nope"))


def test_patient_view_gives_the_row_and_the_kept_trajectory(done):
    data = results(done, view="patient", patient_id="P1").structured_content
    assert data["view"] == "patient" and [r["patient_id"] for r in data["rows"]] == ["P1"]
    trajectory = data["trajectory"]
    assert trajectory["points_in_file"] == len(trajectory["times"]) == 50 and set(trajectory["series"]) == {"Out", "Z"}
    assert trajectory["wt_series"] is not None and len(trajectory["wt_series"]["Out"]) == 50
    other = results(done, view="patient", patient_id="P2")
    assert other.structured_content["trajectory"] is None
    assert "No trajectory was kept for this patient" in other.content[0].text
    assert "needs patient_id" in error_text(results(done, view="patient"))
    assert "'P9' is not a patient" in error_text(results(done, view="patient", patient_id="P9"))


def test_results_can_be_read_while_the_run_is_going(sid, monkeypatch):
    original = cohort._engine_run

    def slow(simulation):
        time.sleep(0.3)
        return original(simulation)

    monkeypatch.setattr(cohort, "_engine_run", slow)
    call("run_cohort", {"session_id": sid, "profiles": ["muts"], "outputs": ["Out"], "sample_count": 20, "workers": 1})
    deadline = time.monotonic() + 30
    data = results(sid).structured_content
    while data["counts"]["ok"] < 1:
        assert time.monotonic() < deadline
        time.sleep(0.05)
        data = results(sid).structured_content
    assert data["state"] == "running" and data["counts"]["pending"] >= 1
    assert any("still going" in n for n in data["notes"])
    rows = results(sid, view="page").structured_content["rows"]
    assert {"ok", "pending"} <= {r["status"] for r in rows} or all(r["status"] == "ok" for r in rows)
    pending = [r for r in rows if r["status"] == "pending"]
    assert all(r["outputs"]["Out"] is None and r["delta_vs_wt"]["Out"] is None for r in pending)
    call("cancel_cohort_run", {"session_id": sid})


def test_no_run_yet_is_an_actionable_error(sid):
    assert "No cohort run in this session" in error_text(results(sid))
    assert "No cohort run in this session" in error_text(call("export_cohort_results", {"session_id": sid}))


def test_compare_groups_reports_groups_tests_and_warnings(done):
    result = call("compare_groups", {"session_id": done, "group_column": "subtype", "clinical_text": CLINICAL})
    assert not result.is_error, result.content
    data = result.structured_content
    assert data["group_column"] == "subtype" and data["id_column"] == "id" and data["test"] == "mann_whitney_u"
    assert data["groups"] == [{"group": "A", "n": 2}, {"group": "B", "n": 2}] and data["clinical_rows"] == 4
    assert [o["output"] for o in data["outputs"]] == ["Out", "Z"]
    first = data["outputs"][0]
    assert [g["group"] for g in first["groups"]] == ["A", "B"] and first["test"]["name"] == "mann_whitney_u"
    assert first["wt"] is not None and (first["test"]["p_value"] is None or 0 <= first["test"]["p_value"] <= 1)
    assert data["no_clinical_row"]["total"] == 0 and data["no_group_value"]["total"] == 0
    text = " ".join(data["warnings"])
    assert "Small group(s)" in text and "not adjusted for comparing 2 outputs" in text
    assert "Mann-Whitney U" in result.content[0].text


def test_compare_groups_reads_a_file_and_names_the_id_column(done, tmp_path):
    path = tmp_path / "clin.csv"
    path.write_text("age,pid,stage\n50,P1,I\n60,P2,I\n70,P3,II\n40,P4,II\n")
    data = call(
        "compare_groups", {"session_id": done, "group_column": "stage", "clinical_path": str(path), "id_column": "pid"}
    ).structured_content
    assert data["id_column"] == "pid" and [g["group"] for g in data["groups"]] == ["I", "II"]


def test_compare_groups_errors_are_actionable(done):
    args = {"session_id": done, "group_column": "subtype"}
    assert "Provide the clinical table" in error_text(call("compare_groups", args))
    assert "is not a readable file" in error_text(call("compare_groups", {**args, "clinical_path": "/no/such.csv"}))
    assert "not a column" in error_text(call("compare_groups", {**args, "clinical_text": "id,x\nP1,A\n"}))
    assert "at least two groups" in error_text(call("compare_groups", {**args, "clinical_text": "id,subtype\nP1,A\nP2,A\n"}))


@pytest.mark.parametrize("kind", ["distribution", "heatmap"])
def test_plot_returns_an_inline_png_and_saves_it(done, kind):
    result = call("plot_cohort", {"session_id": done, "kind": kind})
    assert not result.is_error, result.content
    images = [c for c in result.content if c.type == "image"]
    assert len(images) == 1 and images[0].mime_type == "image/png"
    assert base64.b64decode(images[0].data).startswith(PNG)
    data = result.structured_content
    assert (data["kind"], data["patients_plotted"], data["outputs"], data["groups"]) == (kind, 4, ["Out", "Z"], [])
    saved = Path(data["image_file"]["path"])
    assert saved.is_file() and saved.read_bytes() == base64.b64decode(images[0].data)
    assert data["image_file"]["media_type"] == "image/png" and saved.name.startswith(f"cohort_{data['cohort_run_id']}_{kind}_")
    again = call("plot_cohort", {"session_id": done, "kind": kind}).structured_content
    assert again["image_file"]["path"] == data["image_file"]["path"]  # the same picture is the same file


def test_plot_by_group_and_with_subsets(done):
    grouped = call(
        "plot_cohort", {"session_id": done, "kind": "distribution", "group_column": "subtype", "clinical_text": CLINICAL}
    ).structured_content
    assert grouped["groups"] == [{"group": "A", "n": 2}, {"group": "B", "n": 2}]
    only = call("plot_cohort", {"session_id": done, "kind": "distribution", "outputs": ["Z"]}).structured_content
    assert only["outputs"] == ["Z"]
    heat = call("plot_cohort", {"session_id": done, "kind": "heatmap", "patients": ["P1", "P3"]}).structured_content
    assert heat["patients_plotted"] == 2


def test_plot_argument_errors(done):
    base = {"session_id": done}
    assert "patients applies to the heatmap" in error_text(call("plot_cohort", {**base, "kind": "distribution", "patients": ["P1"]}))
    assert "outputs applies to the distribution" in error_text(call("plot_cohort", {**base, "kind": "heatmap", "outputs": ["Out"]}))
    assert "without group_column" in error_text(call("plot_cohort", {**base, "kind": "heatmap", "clinical_text": CLINICAL}))
    assert "No finished patient has a value" in error_text(
        call("plot_cohort", {**base, "kind": "heatmap", "group_column": "subtype", "clinical_text": "id,subtype\nQ1,A\n"})
    )
    assert "No finished result for patient" in error_text(call("plot_cohort", {**base, "kind": "heatmap", "patients": ["P9"]}))
    assert call("plot_cohort", {**base, "kind": "violin"}).is_error


def test_export_csv_writes_the_results_and_the_state_table(done):
    result = call("export_cohort_results", {"session_id": done})
    assert not result.is_error, result.content
    data = result.structured_content
    assert (data["format"], data["rows"], data["patients_without_line"]) == ("csv", 5, 0)
    names = [f["name"] for f in data["files"]]
    assert names == [f"cohort_{data['cohort_run_id']}_cohort_results.csv",
                     f"cohort_{data['cohort_run_id']}_state_probabilities.csv"]
    table = pd.read_csv(data["files"][0]["path"])
    assert list(table["patient_id"]) == ["WT", "P1", "P2", "P3", "P4"] and "delta_Out" in table.columns
    states = pd.read_csv(data["files"][1]["path"])
    assert list(states["patient_id"]) == list(table["patient_id"]) and states.shape[1] >= 3
    listed = [f["name"] for f in call("list_generated_files", {"session_id": done}).structured_content["files"]]
    assert set(names) <= set(listed)
    assert call("export_cohort_results", {"session_id": done}).structured_content["files"][0]["path"] == data["files"][0]["path"]


def test_export_without_kept_states_says_how_to_get_them(sid):
    call("run_cohort", {"session_id": sid, "profiles": ["muts"], "outputs": ["Out"], "sample_count": 20})
    wait_until(sid)
    data = call("export_cohort_results", {"session_id": sid}).structured_content
    assert len(data["files"]) == 1 and any("keep_states=true" in n for n in data["notes"])


def test_export_profile_txt_for_the_original_r_scripts(done):
    result = call("export_cohort_results", {"session_id": done, "format": "profile_txt"})
    data = result.structured_content
    assert (data["format"], data["rows"], len(data["files"])) == ("profile_txt", 5, 1)
    lines = Path(data["files"][0]["path"]).read_text().splitlines()
    assert lines[0].split("\t") == ["n_profile", "Patient_ID", "Time", "Out", "Z", "TH"]
    assert [line.split("\t")[:2] for line in lines[1:3]] == [["0", "WT"], ["1", "P1"]]
    assert "n_profile 0" in result.content[0].text


def test_the_result_tools_are_listed_with_read_only_hints():
    async def run():
        async with Client(profile_server.mcp) as client:
            return {t.name: t for t in (await client.list_tools()).tools}

    tools = asyncio.run(run())
    for name in ("get_cohort_results", "compare_groups"):
        assert tools[name].annotations.read_only_hint is True
    for name in ("plot_cohort", "export_cohort_results"):
        assert tools[name].annotations.idempotent_hint is True and tools[name].annotations.read_only_hint is False
    assert tools["get_cohort_results"].output_schema is not None
