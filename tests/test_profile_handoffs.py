"""Handoffs between PROFILE, MaBoSS and PhysiCell (spec 08), on real pyMaBoSS models."""
import asyncio
import inspect
import json
import time
from pathlib import Path

import pytest
from mcp import Client

import maboss
from MaBoSS import server as maboss_server
from mcp_biomodelling_servers.handoff import (
    load_handoff_manifest,
    verify_handoff_manifest,
)
from tests.test_handoff_bundles import _hide, _neko_boolean_export, _sandbox
from tests.test_profile_cohort_mcp import MUTANTS, load
from tests.test_profile_cohort_mcp import wait_until as wait_for_cohort
from tests.test_profile_mcp import (  # noqa: F401  (fixtures)
    call,
    clean_sessions,
    error_text,
    session,
)
from tests.test_profile_model import BND, CFG

INHIBIT_X = {"name": "block X", "perturbations": [{"node": "X", "effect": "inhibit"}]}


@pytest.fixture(autouse=True)
def clean_maboss_sessions():
    yield
    for sid in list(maboss_server.session_manager.list_sessions()):
        maboss_server.session_manager.delete_session(sid)


def mcall(name, **arguments):
    """Call one MaBoSS tool over the protocol."""

    async def run():
        async with Client(maboss_server.mcp) as client:
            return await client.call_tool(name, arguments)

    return asyncio.run(run())


def ok(result):
    assert not result.is_error, result.content[0].text
    return result.structured_content


def maboss_session() -> str:
    return maboss_server.session_manager.create_session()


def maboss_with_mini(tmp_path, bnd=BND, cfg=CFG) -> str:
    (tmp_path / "m.bnd").write_text(bnd)
    (tmp_path / "m.cfg").write_text(cfg)
    sid = maboss_session()
    result = mcall("build_simulation", session_id=sid, bnd_path=str(tmp_path / "m.bnd"),
                   cfg_path=str(tmp_path / "m.cfg"))
    assert not result.is_error, result.content[0].text
    return sid


def export_generic(msid, **arguments) -> str:
    data = ok(mcall("export_maboss_profile_handoff", session_id=msid, **arguments))
    return data["manifest_file"]["path"]


def imported(manifest_path=None, **arguments) -> str:
    """A PROFILE session holding the handed-off model and the mutant profile."""
    sid = session()
    if manifest_path is not None:
        arguments["manifest_path"] = manifest_path
    ok(call("import_maboss_handoff", {"session_id": sid, **arguments}))
    load(sid, "muts", "mutants", MUTANTS)
    return sid


def export(sid, patient="P2", **arguments):
    return call("export_patient_model", {"session_id": sid, "patient_id": patient, "profiles": ["muts"], **arguments})


def run_files(bnd, cfg, **parameters) -> float:
    simulation = maboss.load(str(bnd), str(cfg))
    simulation.param.update(parameters)
    table = simulation.run().get_last_nodes_probtraj()
    return float(table["Out"].iloc[0]) if "Out" in table else 0.0


def written(data):
    return [Path(data[key]["path"]) for key in ("bnd_file", "cfg_file", "manifest_file", "provenance_file")
            if data[key] is not None]


# -- MaBoSS -> PROFILE ----------------------------------------------------------


def test_a_generic_model_travels_from_maboss_with_its_provenance(tmp_path):
    msid = maboss_with_mini(tmp_path)
    path = export_generic(msid, biological_context="mini tumour")
    manifest = load_handoff_manifest(path, expected_handoff_type="maboss-to-profile")
    assert manifest.source.server == "MaBoSS" and manifest.network.output_nodes == ["Out"]
    sid = session()
    data = ok(call("import_maboss_handoff", {"session_id": sid, "manifest_path": path}))
    assert data["node_count"] == 6 and data["source_session_id"] == msid
    assert data["lineage"] == [f"MaBoSS session {msid}"]
    assert data["biological_context"] == "mini tumour"
    assert data["declared_output_nodes"]["names"] == ["Out"]
    # The session owns a copy of the files, and holds exactly one model.
    assert Path(data["bnd_path"]).name == "handoff_model.bnd" and Path(data["bnd_path"]).is_file()
    assert "already holds a model" in error_text(call("import_maboss_handoff",
                                                      {"session_id": sid, "manifest_path": path}))


def test_a_changed_file_is_rejected_on_import(tmp_path):
    path = export_generic(maboss_with_mini(tmp_path))
    manifest = load_handoff_manifest(path)
    with open(manifest.bnd_file.path, "a") as bnd:
        bnd.write("// edited\n")
    message = error_text(call("import_maboss_handoff", {"session_id": session(), "manifest_path": path}))
    assert "size changed" in message


def test_exactly_one_source_is_required(tmp_path):
    message = error_text(call("import_maboss_handoff", {"session_id": session()}))
    assert "exactly one" in message


# -- PROFILE -> files -----------------------------------------------------------


@pytest.fixture
def loaded(tmp_path):
    (tmp_path / "m.bnd").write_text(BND)
    (tmp_path / "m.cfg").write_text(CFG)
    sid = session()
    ok(call("load_model", {"session_id": sid, "bnd_path": str(tmp_path / "m.bnd"),
                           "cfg_path": str(tmp_path / "m.cfg")}))
    load(sid, "muts", "mutants", MUTANTS)
    return sid


@pytest.mark.parametrize("patient", ["P1", "P2"])
def test_the_exported_model_is_the_one_the_cohort_simulates(loaded, patient):
    ok(call("run_cohort", {"session_id": loaded, "profiles": ["muts"], "outputs": ["Out"],
                           "sample_count": 200, "seed": 11}))
    wait_for_cohort(loaded)
    row = ok(call("get_cohort_results", {"session_id": loaded, "view": "patient", "patient_id": patient}))["rows"][0]
    data = ok(export(loaded, patient))
    reproduced = run_files(data["bnd_file"]["path"], data["cfg_file"]["path"],
                           sample_count=200, seed_pseudorandom=11, thread_count=1)
    assert reproduced == pytest.approx(row["outputs"]["Out"], abs=1e-12)


def test_a_treated_export_is_the_one_the_screen_simulates(loaded):
    ok(call("screen_treatments", {
        "session_id": loaded, "profiles": ["muts"], "treatments": [INHIBIT_X],
        "objective": [{"output": "Out", "direction": "decrease"}], "sample_count": 200, "seed": 11,
    }))
    deadline = time.monotonic() + 60
    while ok(call("get_screen_status", {"session_id": loaded}))["state"] != "completed":
        assert time.monotonic() < deadline
        time.sleep(0.05)
    view = ok(call("get_screen_results", {"session_id": loaded, "view": "patient", "patient_id": "P1"}))
    data = ok(export(loaded, "P1", treatment=INHIBIT_X))
    assert data["treatment"] == "block X"
    assert Path(data["bnd_file"]["path"]).name == "P1_treated_model.bnd"
    reproduced = run_files(data["bnd_file"]["path"], data["cfg_file"]["path"],
                           sample_count=200, seed_pseudorandom=11, thread_count=1)
    assert reproduced == pytest.approx(view["pairs"][0]["outputs"]["Out"], abs=1e-12)


def test_a_plain_export_carries_changes_and_hashes_but_no_profile_values(loaded):
    data = ok(export(loaded, "P3"))
    assert data["format"] == "bnd_cfg" and data["handoff_type"] is None and data["manifest_file"] is None
    document = json.loads(Path(data["provenance_file"]["path"]).read_text())
    record = document["personalization"]
    assert record["patient_id"] == "P3" and record["patient_id_kind"] == "cohort_identifier"
    assert "not personal data" in document["note"]
    assert [p["name"] for p in record["profiles"]] == ["muts"] and len(record["profiles"][0]["sha256"]) == 64
    assert {(c["node"], c["parameter"]) for c in record["changes"]} == {("Out", "$d_Out"), ("Out", "istate")}
    assert len(record["changes"]) == data["change_count"]
    assert document["generic_model_handoff"] is None and "P1" not in json.dumps(document)


def test_nothing_is_overwritten(loaded):
    ok(export(loaded))
    assert "Refusing to overwrite" in error_text(export(loaded))
    assert export(loaded, artifact_prefix="again").is_error is False


def test_a_pseudonymized_export_does_not_contain_the_patient_id(loaded):
    load(loaded, "named", "mutants", ",X\nTCGA-AB-1234,1\n")
    arguments = {"session_id": loaded, "patient_id": "TCGA-AB-1234", "profiles": ["named"], "pseudonymize": True}
    first = ok(call("export_patient_model", arguments))
    assert first["patient_id"].startswith("patient-") and first["patient_id_kind"] == "pseudonym"
    for path in written(first):
        assert "TCGA-AB-1234" not in path.name and "TCGA-AB-1234" not in path.read_text()
    # The same patient keeps the same pseudonym within the session.
    second = ok(call("export_patient_model", {**arguments, "artifact_prefix": "second"}))
    assert second["patient_id"] == first["patient_id"]
    message = error_text(call("export_patient_model", {**arguments, "artifact_prefix": "TCGA-AB-1234_x"}))
    assert "contains the patient ID" in message
    load(loaded, "only.TCGA-AB-1234", "mutants", ",X\nTCGA-AB-1234,1\n")
    message = error_text(call("export_patient_model", {**arguments, "profiles": ["only.TCGA-AB-1234"]}))
    assert "contains the patient ID" in message


@pytest.mark.parametrize(
    ("arguments", "expected"),
    [
        ({"format": "physicell_handoff"}, "target_cell_type"),
        ({"format": "physicell_handoff", "target_cell_type": "tumour"}, "biological_context"),
        ({"target_cell_type": "tumour"}, "only applies"),
        ({"outputs": ["nope"]}, "Unknown output"),
        ({"treatment": {"perturbations": [{"node": "nope", "effect": "inhibit"}]}}, "unknown node"),
    ],
)
def test_export_errors_are_actionable_and_write_nothing(loaded, arguments, expected):
    assert expected in error_text(export(loaded, **arguments))
    files = ok(call("list_generated_files", {"session_id": loaded}))["files"]
    assert not [f for f in files if f["name"].startswith("P2")]


def test_changed_parent_files_stop_an_export(tmp_path):
    path = export_generic(maboss_with_mini(tmp_path))
    sid = imported(path)
    with open(load_handoff_manifest(path).cfg_file.path, "a") as cfg:
        cfg.write("// edited\n")
    assert "size changed" in error_text(export(sid, format="maboss_handoff"))


# -- PROFILE -> MaBoSS -> PhysiCell ---------------------------------------------


def test_a_patient_model_returns_to_maboss_and_keeps_its_origin(tmp_path):
    msid = maboss_with_mini(tmp_path)
    sid = imported(export_generic(msid, biological_context="mini tumour"))
    data = ok(export(sid, "P1", format="maboss_handoff", treatment=INHIBIT_X))
    manifest = load_handoff_manifest(data["manifest_file"]["path"], expected_handoff_type="profile-to-maboss")
    assert manifest.source.server == "PROFILE" and manifest.biological_context == "mini tumour"
    assert [entry.server for entry in manifest.lineage] == ["MaBoSS"]
    assert manifest.personalization.treatment.name == "block X"
    verify_handoff_manifest(manifest)

    target = maboss_session()
    loaded_model = ok(mcall("import_profile_handoff", session_id=target,
                            manifest_path=data["manifest_file"]["path"]))
    assert loaded_model["output_nodes"] == ["Out"]
    assert not mcall("get_maboss_logical_rules", session_id=target).is_error
    refused = mcall("export_maboss_profile_handoff", session_id=target)
    assert refused.is_error and "already personalized" in refused.content[0].text

    unchanged = ok(mcall("export_maboss_handoff", session_id=target, target_cell_type="tumour",
                         artifact_prefix="unchanged", include_result=False))["manifest"]
    assert unchanged["patient_model"]["personalization"]["patient_id"] == "P1"
    assert unchanged["patient_model"]["model_changed_since_import"] is False
    assert unchanged["biological_context"] == "mini tumour"
    assert not mcall("update_maboss_parameters", session_id=target, parameters={"max_time": 7}).is_error
    changed = ok(mcall("export_maboss_handoff", session_id=target, target_cell_type="tumour",
                       artifact_prefix="changed", include_result=False))["manifest"]
    assert changed["patient_model"]["model_changed_since_import"] is True


def attach_to_physicell(monkeypatch, **arguments):
    from PhysiCell.session_manager import SessionState
    from tests.test_physicell_mcp_errors import _handoff_config
    from tests.test_physicell_mcp_errors import physicell_server as physicell

    state = SessionState(session_id="physicell-child")
    state.config = _handoff_config("tumour")
    monkeypatch.setattr(physicell, "_require_configuration", lambda _: state)
    monkeypatch.setattr(physicell, "PHYSIBOSS_AVAILABLE", True)
    result = inspect.unwrap(physicell.import_maboss_handoff)(
        artifact_prefix="attached", replace_existing=False, session_id=state.session_id, **arguments)
    return result, state


def test_physicell_accepts_a_patient_model(tmp_path, monkeypatch):
    msid = maboss_with_mini(tmp_path)
    sid = imported(export_generic(msid, biological_context="mini tumour"))
    data = ok(export(sid, "P1", format="physicell_handoff", target_cell_type="tumour"))
    result, state = attach_to_physicell(monkeypatch, manifest_path=data["manifest_file"]["path"])
    content = result.structured_content
    assert content["source_manifest"]["handoff_type"] == "profile-to-physicell"
    assert content["source_manifest"]["personalization"]["patient_id"] == "P1"
    assert content["output_nodes"] == ["Out"] and content["neko_manifest"] is None
    assert "Patient: P1" in result.content[0].text
    assert Path(content["bnd_file"]["path"]).read_bytes() == Path(data["bnd_file"]["path"]).read_bytes()
    assert state.maboss_contexts["tumour"].biological_context == "mini tumour"


def test_a_model_loaded_from_files_can_still_go_to_physicell(loaded, monkeypatch):
    data = ok(export(loaded, "P1", format="physicell_handoff", target_cell_type="tumour",
                     biological_context="from files", outputs=["Out", "X"]))
    result, _ = attach_to_physicell(monkeypatch, manifest_path=data["manifest_file"]["path"])
    manifest = result.structured_content["source_manifest"]
    assert manifest["lineage"] == [] and manifest["parent_manifest"] is None
    assert sorted(manifest["network"]["output_nodes"]) == ["Out", "X"]


# -- the whole chain on hosts that share no files --------------------------------


def test_bundles_carry_the_neko_lineage_to_a_patient_model_in_physicell(tmp_path, monkeypatch):
    from NeKo.tools.handoff_bundle import export_handoff_bundle as neko_bundle

    neko_root = _sandbox(monkeypatch, tmp_path, "neko")
    neko_path = _neko_boolean_export(monkeypatch, neko_root)
    neko_manifest = load_handoff_manifest(neko_path)
    transfer = neko_bundle(manifest_path=neko_path).model_dump()
    _hide(neko_root)

    maboss_root = _sandbox(monkeypatch, tmp_path, "maboss")
    msid = maboss_session()
    ok(mcall("import_neko_handoff", session_id=msid, handoff_bundle=transfer))
    path = export_generic(msid)
    generic = ok(mcall("export_handoff_bundle", manifest_path=path))
    assert generic["handoff_type"] == "maboss-to-profile"
    _hide(maboss_root)

    profile_root = _sandbox(monkeypatch, tmp_path, "profile")
    sid = session()
    data = ok(call("import_maboss_handoff", {"session_id": sid, "handoff_bundle": generic}))
    assert [entry.split()[0] for entry in data["lineage"]] == ["NeKo", "MaBoSS"]
    # A BNET-converted model has no $u_/$d_ parameters, so the profile sets initial states.
    load(sid, "muts", "init_cond", ",A\nP1,1\n")
    exported = ok(call("export_patient_model", {
        "session_id": sid, "patient_id": "P1", "profiles": ["muts"], "format": "physicell_handoff",
        "target_cell_type": "tumour",
    }))
    manifest = load_handoff_manifest(exported["manifest_file"]["path"])
    assert [entry.server for entry in manifest.lineage] == ["NeKo", "MaBoSS"]
    assert manifest.lineage[0] == neko_manifest.source
    assert manifest.biological_context == "isolated sandboxes"
    patient = ok(call("export_handoff_bundle", {"manifest_path": exported["manifest_file"]["path"]}))
    assert patient["server"] == "PROFILE" and patient["handoff_type"] == "profile-to-physicell"
    # Patient manifest and CFG; generic manifest, BND, CFG; NeKo manifest, BNET and history.
    # The patient's BND is byte-identical to the generic one, so it travels once.
    assert exported["change_count"] == 1
    assert len(patient["blobs"]) == 8
    _hide(profile_root)

    _sandbox(monkeypatch, tmp_path, "physicell")
    from mcp_biomodelling_servers.handoff_bundle import HandoffBundle

    result, state = attach_to_physicell(monkeypatch, handoff_bundle=HandoffBundle.model_validate(patient))
    assert result.structured_content["source_manifest_file"]["sha256"] == patient["manifest_sha256"]
    assert state.maboss_contexts["tumour"].neko_session_id == neko_manifest.source.session_id


def test_readouts_survive_the_round_trip(tmp_path):
    msid = maboss_with_mini(tmp_path)
    revision = ok(mcall("get_maboss_nodes", session_id=msid))["model_revision"]
    ok(mcall("edit_maboss_readouts", session_id=msid, expected_revision=revision, edits=[
        {"operation": "add", "node": "Score", "rule": "Out | X", "explanation": "summary", "rate_up": 1,
         "rate_down": 1, "initial_probability_on": 0}]))
    sid = imported(export_generic(msid))
    data = ok(export(sid, "P1", format="maboss_handoff"))
    manifest = load_handoff_manifest(data["manifest_file"]["path"])
    assert list(manifest.readouts) == ["Score"]
    target = maboss_session()
    ok(mcall("import_profile_handoff", session_id=target, manifest_path=data["manifest_file"]["path"]))
    assert list(maboss_server.session_manager.get_session(target).readouts) == ["Score"]
