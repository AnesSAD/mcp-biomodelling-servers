"""The rules tools of the PROFILE server (spec 12, M4): what an agent can do with rules.

The agent can look at rules, propose one, and preview what a rule would do. It cannot
accept anything: acceptance is the user's (WB-5, AC-5).
"""
from pathlib import Path

import pytest

from tests.test_profile_mcp import (  # noqa: F401  (fixtures)
    call,
    clean_sessions,
    error_text,
    session,
)

DATA = Path(__file__).parent / "data" / "profile"
OMICS = DATA / "omics"

MAF = (
    "Hugo_Symbol\tTumor_Sample_Barcode\tVariant_Classification\tMA:protein.change\n"
    "AKT2\tP1\tNonsense_Mutation\tR1*\n"  # P1: AKT2 truncated
    "AKT1\tP1\tMissense_Mutation\tE17K\n"  # P1: and AKT1 mutated
    "AKT1\tP2\tMissense_Mutation\tE17K\n"  # P2: only AKT1
    "TP53\tP3\tNonsense_Mutation\tR213*\n"
)


@pytest.fixture
def data_files(tmp_path):
    maf = tmp_path / "mutations.txt"
    maf.write_text(MAF)
    return {"mutations_path": str(maf), "mapping_path": str(OMICS / "mapping.txt")}


@pytest.fixture
def folder(tmp_path):
    return tmp_path / "workspace"


def open_workspace(sid, folder, **inputs):
    return call("open_workspace", {"session_id": sid, "path": str(folder), **inputs})


def rules_of(sid):
    return {rule["id"]: rule for rule in call("list_rules", {"session_id": sid}).structured_content["rules"]}


def load_fumia(sid):
    result = call("load_model", {
        "session_id": sid, "bnd_path": str(DATA / "Fumia2013.bnd"), "cfg_path": str(DATA / "Fumia2013.cfg"),
    })
    assert not result.is_error, result.content[0].text


# ---------------------------------------------------------------------------
# The workspace and listing rules
# ---------------------------------------------------------------------------


def test_opening_a_workspace_writes_the_ready_made_rules_and_remembers_the_inputs(folder, data_files):
    sid = session()

    result = open_workspace(sid, folder, **data_files)

    assert not result.is_error, result.content[0].text
    report = result.structured_content
    assert (folder / "rules.yaml").is_file()
    assert report["rule_count"] == 5
    assert report["inputs"]["mutations_path"].endswith("mutations.txt")

    reopened = open_workspace(sid, folder)  # no inputs given: the saved ones are kept
    assert reopened.structured_content["inputs"] == report["inputs"]
    assert reopened.structured_content["rule_count"] == 5


def test_a_missing_input_file_is_named(folder, data_files):
    sid = session()

    message = error_text(open_workspace(sid, folder, **{**data_files, "oncokb_path": "/nowhere/oncokb.txt"}))

    assert "oncokb_path" in message and "/nowhere/oncokb.txt" in message


def test_the_ready_made_rules_are_listed_active_and_switched_off(folder):
    sid = session()
    open_workspace(sid, folder)

    result = call("list_rules", {"session_id": sid})

    report = result.structured_content
    assert [r["id"] for r in report["rules"]] == [
        "truncating", "driver_oncogene", "driver_suppressor", "amplification", "deep_deletion",
    ]
    assert {r["status"] for r in report["rules"]} == {"active"}
    assert not any(r["enabled"] for r in report["rules"])
    assert (report["active"], report["pending"]) == (5, 0)


def test_rules_cannot_be_listed_before_a_workspace_is_open():
    sid = session()

    assert "open_workspace" in error_text(call("list_rules", {"session_id": sid}))
