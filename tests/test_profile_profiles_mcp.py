"""Protocol-level tests for load_profile, list_profiles and inspect_profile."""
from pathlib import Path

import pytest

from tests.test_profile_mcp import (  # noqa: F401  (fixtures)
    ROOT,
    call,
    clean_sessions,
    error_text,
    files,
    session,
)
from tests.test_profile_model import BND, CFG

CSV = "\n".join(
    [
        '"","A","X","Nope","Z"',
        '"P1",0.5,1,1,0.2',
        '"P2",NA,0,0,NA',
        '"P3",NA,NA,NA,NA',
    ]
)


@pytest.fixture
def sid(files):  # noqa: F811
    sid = session("profiles")
    assert not call("load_model", {"session_id": sid, **files}).is_error
    return sid


def load(sid, name="p", kind="rates_basic", csv=CSV, **extra):
    return call("load_profile", {"session_id": sid, "name": name, "kind": kind, "csv_text": csv, **extra})


def test_load_profile_returns_the_validation_report(sid):
    result = load(sid)
    assert not result.is_error, result.content
    report = result.structured_content
    assert report["server"] == "PROFILE" and report["session_id"] == sid
    assert (report["name"], report["kind"]) == ("p", "rates_basic")
    assert report["patient_count"] == 3 and report["node_count"] == 3 and report["source_column_count"] == 4
    assert report["aggregation"] == "none" and len(report["profile_hash"]) == 64
    assert report["columns"]["names"] == ["A", "X", "Z"]
    assert report["unknown_column_total"] == 1 and report["unknown_columns"] == [{"column": "Nope", "suggestions": []}]
    assert report["ignored_columns"] == [{"column": "Z", "reason": "node has no $u_/$d_ rate parameters"}]
    assert report["coverage"]["zero_coverage_patients"]["names"] == ["P3"]
    assert (report["coverage"]["minimum"], report["coverage"]["maximum"]) == (0, 2)
    assert report["mapping"] is None
    text = result.content[0].text
    assert "3 patients" in text and "WARNING" in text and "NEXT STEP: call inspect_profile" in text


def test_load_profile_from_a_file_and_a_mapping_file(sid, tmp_path):
    (tmp_path / "p.csv").write_text(",G1,G2,G4\nP1,0,1,1\nP2,1,1,0\n")
    (tmp_path / "map.txt").write_text("Node\tHGNC.symbols\nX\tG1,G2\nB\tG4\n")
    report = call(
        "load_profile",
        {"session_id": sid, "name": "genes", "kind": "mutants", "csv_path": str(tmp_path / "p.csv"),
         "mapping_path": str(tmp_path / "map.txt")},
    ).structured_content
    assert report["aggregation"] == "agreement" and report["columns"]["names"] == ["X", "B"]
    assert report["mapping"]["mapped_nodes"] == 2 and report["mapping"]["nodes_not_in_model"]["total"] == 0
    inspected = call("inspect_profile", {"session_id": sid, "name": "genes", "patients": ["P1", "P2"]})
    values = {r["patient_id"]: r["values"] for r in inspected.structured_content["patients"]}
    assert values == {"P1": {"B": 1.0}, "P2": {"X": 1.0, "B": 0.0}}  # P1's X genes disagree: NA


def test_inline_mapping_text_and_csv_are_stored_as_artifacts(sid):
    result = load(sid, "g", "init_cond", ",G1,G2\nP1,0.2,0.4\n", mapping_text="X\tG1,G2\n")
    assert not result.is_error, result.content
    assert result.structured_content["aggregation"] == "mean"
    listed = call("list_generated_files", {"session_id": sid}).structured_content
    suffixes = sorted(f["suffix"] for f in listed["files"])
    assert {".csv", ".txt"} <= set(suffixes)  # inline sources are kept next to the session metadata


def test_load_profile_needs_a_loaded_model():
    other = session()
    assert "No model loaded" in error_text(load(other))


def test_names_are_validated_and_never_reused(sid):
    assert not load(sid, "cohort-1.mut").is_error
    assert "already loaded" in error_text(load(sid, "cohort-1.mut"))
    for bad in ("", "has space", "-lead", "a/b", "x" * 65):
        assert call("load_profile", {"session_id": sid, "name": bad, "kind": "init_cond", "csv_text": CSV}).is_error
    assert call("list_profiles", {"session_id": sid}).structured_content["count"] == 1  # failures stored nothing


def test_kind_must_be_one_of_the_four(sid):
    assert load(sid, kind="expression").is_error


def test_source_errors_are_actionable(sid, tmp_path):
    assert "csv_path or csv_text" in error_text(call("load_profile", {"session_id": sid, "name": "p", "kind": "init_cond"}))
    assert "not both" in error_text(load(sid, csv_path="x.csv"))
    assert "csv_text instead" in error_text(
        call("load_profile", {"session_id": sid, "name": "p", "kind": "init_cond", "csv_path": "/no/such.csv"})
    )
    assert "mapping_text instead" in error_text(load(sid, mapping_path="/no/such.txt"))
    assert "no tab" in error_text(load(sid, mapping_text="X G1,G2\n"))
    assert "must be between 0 and 1" in error_text(load(sid, "bad", "init_cond", ",A\nP1,3\n"))
    assert "exceeds" in error_text(load(sid, csv="x" * (16 * 1024 * 1024 + 1)))
    assert "more than 5000 patients" in error_text(
        load(sid, csv=",A\n" + "".join(f"P{i},1\n" for i in range(5001)))
    )
    assert call("list_profiles", {"session_id": sid}).structured_content["count"] == 0


def test_list_profiles_reports_kinds_hashes_and_the_common_patients(sid):
    assert call("list_profiles", {"session_id": sid}).structured_content["count"] == 0
    assert "No profiles loaded" in call("list_profiles", {"session_id": sid}).content[0].text
    first = load(sid, "a", "init_cond", ",A\nP1,1\nP2,1\nP3,1\n").structured_content
    one = call("list_profiles", {"session_id": sid}).structured_content
    assert one["common_patient_count"] is None and one["profiles"][0]["profile_hash"] == first["profile_hash"]
    load(sid, "b", "mutants", ",X\nP3,1\nP4,0\n")
    both = call("list_profiles", {"session_id": sid})
    listed = both.structured_content
    assert [(p["name"], p["kind"]) for p in listed["profiles"]] == [("a", "init_cond"), ("b", "mutants")]
    assert listed["common_patient_count"] == 1
    assert [p["patients_outside_intersection"] for p in listed["profiles"]] == [2, 1]
    assert "present in every profile: 1" in both.content[0].text


def test_inspect_profile_pages_patient_coverage(sid):
    load(sid, "p", "rates_basic")
    page = call("inspect_profile", {"session_id": sid, "name": "p", "limit": 2})
    data = page.structured_content
    assert (data["patient_total"], data["patient_offset"], len(data["patients"])) == (3, 0, 2)
    assert [(r["patient_id"], r["coverage"], r["non_missing_values"], r["values"]) for r in data["patients"]] == [
        ("P1", 2, 3, None), ("P2", 1, 1, None)]
    assert "More patients: call inspect_profile(name='p', offset=2)" in page.content[0].text
    rest = call("inspect_profile", {"session_id": sid, "name": "p", "offset": 2}).structured_content
    assert [r["patient_id"] for r in rest["patients"]] == ["P3"] and rest["patient_offset"] == 2
    assert data["summary"]["name"] == "p" and data["coverage"]["zero_coverage_patients"]["names"] == ["P3"]


def test_inspect_profile_reads_values_in_a_column_window(sid):
    load(sid, "p", "rates_basic")
    full = call("inspect_profile", {"session_id": sid, "name": "p", "patients": ["P2", "P1"]}).structured_content
    assert [r["patient_id"] for r in full["patients"]] == ["P2", "P1"]  # the requested order
    assert full["patients"][1]["values"] == {"A": 0.5, "X": 1.0, "Z": 0.2}
    assert full["patients"][0]["values"] == {"X": 0.0}  # missing values are left out
    window = call("inspect_profile", {"session_id": sid, "name": "p", "patients": ["P1"],
                                      "column_offset": 1, "column_limit": 1})
    data = window.structured_content
    assert data["patients"][0]["values"] == {"X": 1.0}
    assert (data["column_total"], data["column_offset"], data["columns_in_window"]) == (3, 1, 1)
    assert "column_offset=2" in window.content[0].text


def test_inspect_profile_errors(sid):
    assert "No profile named 'nope'" in error_text(call("inspect_profile", {"session_id": sid, "name": "nope"}))
    load(sid, "p", "rates_basic")
    assert "Unknown patient(s) in profile 'p': Q9" in error_text(
        call("inspect_profile", {"session_id": sid, "name": "p", "patients": ["P1", "Q9"]})
    )
    assert call("inspect_profile", {"session_id": sid, "name": "p", "patients": [f"P{i}" for i in range(26)]}).is_error
    assert call("inspect_profile", {"session_id": sid, "name": "p", "limit": 101}).is_error


def test_profiles_belong_to_their_session(files):  # noqa: F811
    first, second = session(), session()
    for s in (first, second):
        call("load_model", {"session_id": s, **files})
    load(first, "p", "init_cond")
    assert call("list_profiles", {"session_id": second}).structured_content["count"] == 0
    assert not load(second, "p", "init_cond").is_error  # same name in another session
    counts = {s["session_id"]: s["profile_count"] for s in call("list_sessions").structured_content["sessions"]}
    assert counts == {first: 1, second: 1}


def test_a_real_model_profile_with_unknown_and_ignored_columns():
    sid = session()
    call("load_model", {"session_id": sid,
                        "bnd_path": str(ROOT / "models" / "Montagud2021_Prostate_Cancer.bnd"),
                        "cfg_path": str(ROOT / "models" / "Montagud2021_Prostate_Cancer.cfg")})
    csv = ",AKT,akt,AMPK,AR,Androgen,Apoptosis\nMB-1,1,1,0,0.4,1,0\nMB-2,0,NA,NA,NA,0.5,1\nMB-3,NA,NA,NA,NA,NA,NA\n"
    report = load(sid, "pca", "rates_advanced", csv).structured_content
    assert report["columns"]["names"] == ["AKT", "AMPK", "Androgen", "Apoptosis", "AR"]  # model order
    assert report["unknown_columns"] == [{"column": "akt", "suggestions": ["AKT"]}]
    assert report["coverage"]["zero_coverage_patients"]["names"] == ["MB-3"]
    ignored = {c["column"] for c in report["ignored_columns"]}
    assert "Apoptosis" in ignored and "Androgen" not in ignored  # an output regulates nothing; an input counts
