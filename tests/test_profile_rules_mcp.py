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


# ---------------------------------------------------------------------------
# Proposing a rule
# ---------------------------------------------------------------------------

AKT1_RULE = {
    "id": "akt1_missense",
    "name": "AKT1 missense is an activation",
    "value": 1,
    "genes": ["AKT1"],
    "variant_classes": ["Missense_Mutation"],
    "request": "Missense mutations in AKT1 should count as an activation.",
}


def propose(sid, **fields):
    return call("propose_rule", {"session_id": sid, **{**AKT1_RULE, **fields}})


def test_a_proposed_rule_is_pending_and_keeps_the_users_sentence(folder):
    sid = session()
    open_workspace(sid, folder)

    result = propose(sid)

    assert not result.is_error, result.content[0].text
    rule = result.structured_content["rule"]
    assert (rule["author"], rule["status"], rule["enabled"]) == ("agent", "pending", True)
    assert rule["request"] == AKT1_RULE["request"]
    assert "Missense mutations in AKT1" in (folder / "rules.yaml").read_text()
    assert "mcp-profile-server accept" in result.content[0].text  # how the user accepts it
    listed = call("list_rules", {"session_id": sid}).structured_content
    assert (listed["active"], listed["pending"], listed["switched_on"]) == (5, 1, 0)  # nothing new is run
    assert rules_of(sid)["truncating"]["status"] == "active"  # the other rules are untouched


def test_the_agent_cannot_replace_a_rule_that_exists(folder):
    sid = session()
    open_workspace(sid, folder)
    propose(sid)

    assert "already exists" in error_text(propose(sid, value=0))
    assert "already exists" in error_text(propose(sid, id="truncating"))  # not even a ready-made one


def refused(result, field):
    """The call failed because of ``field``, not because the tool is missing."""
    text = error_text(result)
    assert "nknown tool" not in text, text
    assert field in text, text


@pytest.mark.parametrize(
    ("change", "field"),
    [
        ({"driver_role": "oncogen"}, "driver_role"),
        ({"predictions": ["SIFT:tolerated"]}, "predictions"),
        ({"value": 2}, "value"),
        ({"copy_number": 1}, "copy_number"),
        ({"id": "Not A Slug"}, "id"),
        ({"request": "   "}, "request"),
        ({"genes": ["G"] * 101}, "genes"),
    ],
)
def test_a_proposal_the_engine_cannot_run_is_refused(folder, change, field):
    sid = session()
    open_workspace(sid, folder)

    refused(propose(sid, **change), field)

    assert rules_of(sid).keys() == {"truncating", "driver_oncogene", "driver_suppressor", "amplification", "deep_deletion"}


def test_a_copy_number_rule_cannot_carry_variant_conditions(folder):
    sid = session()
    open_workspace(sid, folder)

    message = error_text(propose(sid, copy_number=2))  # the AKT1 rule has genes and variant classes

    assert "copy-number rule" in message


def test_arguments_that_would_grant_acceptance_are_ignored(folder):
    sid = session()
    open_workspace(sid, folder)

    # The tool does not declare these, and the server drops undeclared arguments: they cannot take effect.
    result = propose(sid, status="active", author="user", enabled=False)

    rule = result.structured_content["rule"]
    assert (rule["author"], rule["status"], rule["enabled"]) == ("agent", "pending", True)
    assert rules_of(sid)["akt1_missense"]["status"] == "pending"


def test_there_is_no_tool_that_accepts_a_rule():
    import asyncio

    from mcp import Client

    from tests.test_profile_mcp import mcp

    async def names():
        async with Client(mcp) as client:
            return [tool.name for tool in (await client.list_tools()).tools]

    tools = asyncio.run(names())

    assert {"open_workspace", "list_rules", "propose_rule"} <= set(tools)
    assert not [name for name in tools if "accept" in name or "approve" in name]


def test_a_rule_cannot_be_proposed_before_a_workspace_is_open():
    sid = session()

    assert "open_workspace" in error_text(propose(sid))


# ---------------------------------------------------------------------------
# Previewing a rule
# ---------------------------------------------------------------------------


def preview(sid, rule_id="akt1_missense", **arguments):
    return call("preview_rules", {"session_id": sid, "rule_id": rule_id, **arguments})


def switch_on_truncating(folder):
    path = folder / "rules.yaml"
    text = path.read_text()
    assert "enabled: false" in text
    path.write_text(text.replace("enabled: false", "enabled: true", 1))  # the first rule is 'truncating'


@pytest.fixture
def ready(folder, data_files):
    """A session with the model, a workspace with truncating on, and a pending AKT1 proposal."""
    sid = session()
    load_fumia(sid)
    open_workspace(sid, folder, **data_files)
    switch_on_truncating(folder)
    assert not propose(sid).is_error
    return sid


def test_a_pending_rule_is_previewed_as_if_it_were_accepted(ready):
    result = preview(ready)

    assert not result.is_error, result.content[0].text
    report = result.structured_content
    assert "accepted and switched on" in report["assumes"]
    assert (report["calls"], report["applied"], report["overridden"]) == (2, 2, 0)
    assert report["patients"]["names"] == ["P1", "P2"]  # P3 is not touched
    assert report["nodes"]["names"] == ["AKT"]
    changes = {(r["patient"], r["node"]): (r["before"], r["after"]) for r in report["node_changes"]}
    assert changes == {("P1", "AKT"): ("0", "NA"), ("P2", "AKT"): ("NA", "1")}
    assert report["stays_na"] == [{"patient": "P1", "node": "AKT", "genes": "AKT1=1, AKT2=0"}]
    assert "Nothing was simulated" in result.content[0].text


def test_previewing_changes_nothing(ready, folder):
    first = preview(ready).structured_content
    assert first["calls"] == 2  # a real preview, not an error
    before = (folder / "rules.yaml").read_text()

    second = preview(ready).structured_content

    assert first == second
    assert (folder / "rules.yaml").read_text() == before
    assert rules_of(ready)["akt1_missense"]["status"] == "pending"  # still not accepted, still not run


def test_a_rule_can_be_previewed_switched_off(ready):
    report = preview(ready, "truncating", enabled=False).structured_content

    assert "switched off" in report["assumes"]
    assert report["patients"]["names"] == ["P1", "P3"]  # the AKT2 and TP53 calls it makes
    assert report["calls"] == 2


def test_a_pending_proposal_does_not_leak_into_another_preview(ready):
    with_proposal = preview(ready, "truncating", enabled=False).structured_content

    assert "akt1_missense" not in str(with_proposal["nodes"])  # the proposal is not run, so it is not in the base
    assert with_proposal["node_changes"][0]["after"] == "NA"


def test_a_rule_that_is_already_active_and_on_changes_nothing(ready, folder):
    from PROFILE.cli import accept_main

    assert accept_main(["--workspace", str(folder), "--yes", "akt1_missense"]) == 0

    result = preview(ready)

    assert result.structured_content["patients"]["total"] == 0
    assert "already active and on" in result.content[0].text


def test_a_preview_needs_a_model_data_and_a_known_rule(folder, data_files):
    sid = session()
    open_workspace(sid, folder, **{"mapping_path": data_files["mapping_path"]})
    assert "load_model" in error_text(preview(sid))

    load_fumia(sid)
    assert "mutations_path" in error_text(preview(sid))

    open_workspace(sid, folder, **data_files)
    assert "no_such_rule" in error_text(preview(sid, "no_such_rule"))
    assert "open_workspace" in error_text(preview(session()))


# ---------------------------------------------------------------------------
# Accepting, as the user (until the workbench exists)
# ---------------------------------------------------------------------------


def test_accepting_shows_the_rule_and_asks_first(ready, folder, monkeypatch, capsys):
    from PROFILE.cli import accept_main

    monkeypatch.setattr("builtins.input", lambda prompt="": "n")
    assert accept_main(["--workspace", str(folder), "akt1_missense"]) == 1
    shown = capsys.readouterr().out
    assert "AKT1 missense is an activation" in shown and "Missense mutations in AKT1" in shown
    assert rules_of(ready)["akt1_missense"]["status"] == "pending"

    monkeypatch.setattr("builtins.input", lambda prompt="": "y")
    assert accept_main(["--workspace", str(folder), "akt1_missense"]) == 0
    assert rules_of(ready)["akt1_missense"]["status"] == "active"


def test_accepting_an_unknown_rule_or_folder_fails_clearly(folder, capsys):
    from PROFILE.cli import accept_main

    assert accept_main(["--workspace", str(folder), "--yes", "x"]) == 1
    assert "rules.yaml" in capsys.readouterr().err

    folder.mkdir()
    sid = session()
    open_workspace(sid, folder)
    assert accept_main(["--workspace", str(folder), "--yes", "nope"]) == 1
    assert "no rule 'nope'" in capsys.readouterr().err.lower().replace("there is ", "")


def test_the_server_command_accepts_rules_through_its_accept_subcommand(ready, folder, monkeypatch):
    import sys

    import PROFILE
    import PROFILE.cli
    from mcp_biomodelling_servers.profile import main

    # In the installed package the folder is mcp_biomodelling_servers.PROFILE; stand it in here.
    monkeypatch.setitem(sys.modules, "mcp_biomodelling_servers.PROFILE", PROFILE)
    monkeypatch.setitem(sys.modules, "mcp_biomodelling_servers.PROFILE.cli", PROFILE.cli)

    with pytest.raises(SystemExit) as stopped:
        main(["accept", "--workspace", str(folder), "--yes", "akt1_missense"])

    assert stopped.value.code == 0
    assert rules_of(ready)["akt1_missense"]["status"] == "active"
