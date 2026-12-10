"""Protocol-level tests for preview_personalization."""
import pytest

from tests.test_profile_mcp import (  # noqa: F401  (fixtures)
    call,
    clean_sessions,
    error_text,
    files,
    session,
)


@pytest.fixture
def sid(files):  # noqa: F811
    sid = session("personalize")
    assert not call("load_model", {"session_id": sid, **files}).is_error
    load(sid, "basic", "rates_basic", ",X,Out,Z\nP1,1,0.5,0.9\nP2,0,NA,NA\n")
    load(sid, "muts", "mutants", ",X,Z\nP1,0,1\nP3,1,1\n")
    return sid


def load(sid, name, kind, csv):
    result = call("load_profile", {"session_id": sid, "name": name, "kind": kind, "csv_text": csv})
    assert not result.is_error, result.content
    return result


def preview(sid, **arguments):
    return call("preview_personalization", {"session_id": sid, "patient_id": "P1", "profiles": ["basic", "muts"], **arguments})


def test_preview_lists_every_change_in_order(sid):
    result = preview(sid, rate_factor=100)
    assert not result.is_error, result.content
    data = result.structured_content
    assert data["server"] == "PROFILE" and data["patient_id"] == "P1"
    assert [p["name"] for p in data["profiles"]] == ["basic", "muts"] and len(data["profiles"][0]["profile_hash"]) == 64
    assert data["rate_factor"] == 100 and data["reset_inputs_to"] is None
    assert data["changes_by_method"] == {"rates_basic": 6, "mutants": 2}
    changes = {(c["node"], c["parameter"], c["method"]): c for c in data["changes"]}
    assert changes[("X", "$u_X", "rates_basic")]["after"] == 100.0
    assert changes[("X", "$d_X", "rates_basic")]["after"] == 0.01
    assert changes[("X", "istate", "rates_basic")]["before"] == 0.5
    # the mutant acts on what rates_basic left, and its istate step starts from rates_basic's value
    assert (changes[("X", "$u_X", "mutants")]["before"], changes[("X", "$u_X", "mutants")]["after"]) == (100.0, 0.0)
    assert (changes[("X", "istate", "mutants")]["before"], changes[("X", "istate", "mutants")]["after"]) == (1.0, 0.0)
    assert [(s["node"], s["method"]) for s in data["skipped"]] == [("Z", "rates_basic"), ("Z", "mutants")]
    assert data["skipped_total"] == 2 and "no $u_/$d_" in data["skipped"][0]["reason"]
    text = result.content[0].text
    assert "Nothing was simulated" in text and "X $u_X: 1 → 100 [rates_basic]" in text and "SKIPPED Z" in text


def test_preview_pages_and_filters_changes(sid):
    first = preview(sid, rate_factor=100, limit=3)
    data = first.structured_content
    assert (data["change_total"], data["offset"], data["returned"]) == (8, 0, 3)
    assert "More changes: call again with offset=3" in first.content[0].text
    rest = preview(sid, rate_factor=100, offset=3, limit=100).structured_content
    assert rest["returned"] == 5 and rest["changes"][0]["parameter"] == "$u_Out"
    only = preview(sid, rate_factor=100, method="mutants").structured_content
    assert only["change_total"] == 2 and {c["method"] for c in only["changes"]} == {"mutants"}
    assert only["changes_by_method"] == {"rates_basic": 6, "mutants": 2}  # counts ignore the filter


def test_reset_inputs_to_adds_the_original_preparation(sid):
    data = preview(sid, rate_factor=100, reset_inputs_to=0.5).structured_content
    prepared = [(c["node"], c["before"], c["after"]) for c in data["changes"] if c["method"] == "reset_inputs"]
    assert prepared == [("A", 0.25, 0.5), ("K", 0.5, 1.0)]
    assert data["reset_inputs_to"] == 0.5


def test_a_patient_missing_from_a_profile_is_explained(sid):
    assert "Patient 'P2' is not in profile 'muts'" in error_text(preview(sid, patient_id="P2", rate_factor=100))
    only_basic = call("preview_personalization", {"session_id": sid, "patient_id": "P2", "profiles": ["basic"],
                                                  "rate_factor": 100})
    assert not only_basic.is_error


def test_input_errors_are_actionable(sid):
    assert "rate_factor is required" in error_text(preview(sid))
    assert preview(sid, rate_factor=1).is_error and preview(sid, rate_factor=100, reset_inputs_to=1.5).is_error
    assert "too large" in error_text(preview(sid, rate_factor=1e9))
    assert "No profile named 'nope'" in error_text(preview(sid, profiles=["nope"], rate_factor=100))
    load(sid, "again", "mutants", ",X\nP1,1\n")
    assert "at most one profile per kind" in error_text(preview(sid, profiles=["muts", "again"]))
    assert preview(sid, profiles=[]).is_error
    other = session()
    assert "No model loaded" in error_text(call("preview_personalization", {"session_id": other, "patient_id": "P1", "profiles": ["x"]}))


def test_rate_factor_is_not_needed_without_a_rates_profile(sid):
    data = call("preview_personalization", {"session_id": sid, "patient_id": "P1", "profiles": ["muts"]}).structured_content
    assert data["changes_by_method"] == {"mutants": 2}
    with_factor = call("preview_personalization", {"session_id": sid, "patient_id": "P1", "profiles": ["muts"],
                                                   "rate_factor": 10}).structured_content
    assert "rate_factor was given but" in with_factor["notes"][0]


def test_the_preview_does_not_change_the_session(sid):
    before = call("inspect_model", {"session_id": sid, "nodes": ["X"]}).structured_content
    preview(sid, rate_factor=100)
    assert call("inspect_model", {"session_id": sid, "nodes": ["X"]}).structured_content == before
