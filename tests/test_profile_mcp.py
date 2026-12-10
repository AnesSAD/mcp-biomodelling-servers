"""Protocol-level tests for the PROFILE server: sessions, load_model, inspect_model."""
import asyncio
from pathlib import Path
from typing import Any

import pytest
from mcp import Client

from PROFILE import server as profile_server
from PROFILE.session_manager import session_manager
from tests.test_profile_model import BND, CFG

mcp = profile_server.mcp
ROOT = Path(__file__).resolve().parent.parent


@pytest.fixture(autouse=True)
def clean_sessions():
    yield
    for sid in list(session_manager.list_sessions()):
        session_manager.delete_session(sid)


@pytest.fixture
def files(tmp_path):
    (tmp_path / "m.bnd").write_text(BND)
    (tmp_path / "m.cfg").write_text(CFG)
    return {"bnd_path": str(tmp_path / "m.bnd"), "cfg_path": str(tmp_path / "m.cfg")}


def call(name: str, arguments: dict[str, Any] | None = None, *, steps: list | None = None):
    async def run():
        async with Client(mcp) as client:
            return await client.call_tool(name, arguments or {})

    return asyncio.run(run())


def session(label: str | None = None) -> str:
    return call("create_session", {"label": label} if label else {}).content[0].text.split()[2]


def error_text(result) -> str:
    assert result.is_error, "expected a tool error"
    return result.content[0].text


def test_server_exposes_the_prompt_and_manual_resource():
    async def run():
        async with Client(mcp) as client:
            prompts = await client.list_prompts()
            resources = await client.list_resources()
            manual = await client.read_resource("docs://profile/agent_manual")
            return prompts, resources, manual

    prompts, resources, manual = asyncio.run(run())
    assert [p.name for p in prompts.prompts] == ["profile_workflow_prompt"]
    assert sorted(str(r.uri) for r in resources.resources) == [
        "docs://profile/agent_manual", "docs://profile/personalization_methods"]
    assert "PROFILE Agent Operations Manual" in manual.contents[0].text


def test_load_model_reports_how_the_model_was_classified(files):
    sid = session("mini")
    result = call("load_model", {"session_id": sid, **files})
    assert not result.is_error
    report = result.structured_content
    assert report["server"] == "PROFILE" and report["session_id"] == sid
    assert report["node_count"] == 6 and report["edge_count"] == 7  # input A regulates itself
    assert report["graph_source"] == "logic"
    assert report["input_nodes"]["names"] == ["A"]
    assert report["constant_nodes"]["names"] == ["K"]
    assert report["declared_output_nodes"]["names"] == ["Out"]
    assert report["suggested_output_nodes"]["names"] == ["Out", "Z"]
    assert report["nodes_without_rate_parameters"]["names"] == ["Z"]
    assert report["nodes_with_dual_regulators"]["names"] == ["B"]
    warnings = " ".join(report["warnings"])
    assert "no $u_X/$d_X" in warnings and "dual regulators" in warnings
    assert "NEXT STEP" in result.content[0].text


def test_load_model_accepts_inline_text_and_stores_it_as_artifacts():
    sid = session()
    result = call("load_model", {"session_id": sid, "bnd_text": BND, "cfg_text": CFG})
    assert not result.is_error, result.content
    report = result.structured_content
    assert Path(report["bnd_path"]).name.startswith("inline-") and Path(report["bnd_path"]).is_file()
    assert Path(report["cfg_path"]).suffix == ".cfg"


def test_load_model_input_errors_are_actionable(files):
    sid = session()
    assert "either bnd_path or bnd_text" in error_text(
        call("load_model", {"session_id": sid, **files, "bnd_text": BND})
    ).replace("Provide either bnd_path or bnd_text", "either bnd_path or bnd_text")
    assert "bnd_text instead" in error_text(
        call("load_model", {"session_id": sid, "bnd_path": "/no/such.bnd", "cfg_path": files["cfg_path"]})
    )
    assert "both the .bnd and the .cfg" in error_text(call("load_model", {"session_id": sid, "bnd_path": files["bnd_path"]}))
    assert "Error loading MaBoSS model" in error_text(
        call("load_model", {"session_id": sid, "bnd_text": "Node A { logic = (A & ; }", "cfg_text": "sample_count = 1;"})
    )


def test_a_session_holds_one_model(files):
    sid = session()
    assert not call("load_model", {"session_id": sid, **files}).is_error
    assert "already holds a model" in error_text(call("load_model", {"session_id": sid, **files}))
    other = session()
    assert not call("load_model", {"session_id": other, **files}).is_error


def test_models_in_different_sessions_stay_separate(files):
    first, second = session(), session()
    call("load_model", {"session_id": first, **files})
    call("load_model", {"session_id": second, "bnd_path": str(ROOT / "models" / "Montagud2021_Prostate_Cancer.bnd"),
                        "cfg_path": str(ROOT / "models" / "Montagud2021_Prostate_Cancer.cfg")})
    nodes = {s["session_id"]: s["node_count"] for s in call("list_sessions").structured_content["sessions"]}
    assert nodes == {first: 6, second: 133}


def test_reggraph_text_and_path_override_the_derived_graph(files, tmp_path):
    reggraph = "Out -> A\nX -| Out\n"
    sid = session()
    report = call("load_model", {"session_id": sid, **files, "reggraph_text": reggraph}).structured_content
    assert report["graph_source"] == "reggraph" and report["edge_count"] == 2
    assert report["nodes_with_dual_regulators"]["total"] == 0
    (tmp_path / "m.reggraph").write_text(reggraph)
    other = session()
    report = call("load_model", {"session_id": other, **files, "reggraph_path": str(tmp_path / "m.reggraph")}).structured_content
    assert report["graph_source"] == "reggraph"


def test_reggraph_errors_are_actionable(files, tmp_path):
    sid = session()
    assert "not both" in error_text(call("load_model", {"session_id": sid, **files, "reggraph_text": "", "reggraph_path": "x"}))
    assert "unknown node 'Nope'" in error_text(call("load_model", {"session_id": sid, **files, "reggraph_text": "A -> Nope"}))
    assert "reggraph_text instead" in error_text(call("load_model", {"session_id": sid, **files, "reggraph_path": "/missing"}))


def test_inspect_model_before_loading_a_model_says_what_to_do():
    sid = session()
    assert "No model loaded" in error_text(call("inspect_model", {"session_id": sid}))


def test_inspect_model_returns_regulators_rates_and_initial_state(files):
    sid = session()
    call("load_model", {"session_id": sid, **files})
    result = call("inspect_model", {"session_id": sid, "nodes": ["A", "X", "Z"]})
    assert not result.is_error
    by_name = {n["name"]: n for n in result.structured_content["nodes"]}
    a, x, z = by_name["A"], by_name["X"], by_name["Z"]
    assert a["kind"] == "input" and a["initial_probability_on"] == pytest.approx(0.25)
    assert x["activators"] == ["A"] and x["inhibitors"] == ["B"] and x["regulates"] == ["B", "Out"]
    assert x["regulation_method"] == "functional"
    assert x["rate_expressions"]["up"] == "@logic ? $u_X : 0" and x["parameters"] == {"$d_X": 1.0, "$u_X": 1.0}
    assert z["has_rate_parameters"] is False and z["parameters"] == {}


def test_inspect_model_pages_and_filters(files):
    sid = session()
    call("load_model", {"session_id": sid, **files})
    page = call("inspect_model", {"session_id": sid, "limit": 4}).structured_content
    assert (page["total_nodes"], page["returned"], page["offset"]) == (6, 4, 0)
    rest = call("inspect_model", {"session_id": sid, "limit": 4, "offset": 4}).structured_content
    assert [n["name"] for n in rest["nodes"]] == ["Out", "Z"]
    regulated = call("inspect_model", {"session_id": sid, "kind": "regulated"}).structured_content
    assert regulated["total_nodes"] == 4
    assert "More nodes: call inspect_model(offset=4)" in call("inspect_model", {"session_id": sid, "limit": 4}).content[0].text


def test_inspect_model_rejects_unknown_nodes_and_kinds(files):
    sid = session()
    call("load_model", {"session_id": sid, **files})
    assert "Unknown node(s): Nope" in error_text(call("inspect_model", {"session_id": sid, "nodes": ["A", "Nope"]}))
    assert "kind must be" in error_text(call("inspect_model", {"session_id": sid, "kind": "output"}))
    assert call("inspect_model", {"session_id": sid, "nodes": [f"N{i}" for i in range(26)]}).is_error


def test_unknown_session_is_reported(files):
    assert "Unknown PROFILE session" in error_text(call("load_model", {"session_id": "nope", **files}))


def test_session_lifecycle_and_generated_files():
    sid = session("lifecycle")
    call("load_model", {"session_id": sid, "bnd_text": BND, "cfg_text": CFG})
    listed = call("list_generated_files", {"session_id": sid}).structured_content
    assert listed["scope"] == "session" and listed["count"] >= 2
    on_disk = call("list_artifact_sessions").structured_content
    assert any(s["session_id"] == sid and s["label"] == "lifecycle" for s in on_disk["sessions"])
    cleaned = call("clean_generated_files", {"session_id": sid}).structured_content
    assert cleaned["removed_count"] >= 2
    assert call("inspect_model", {"session_id": sid, "limit": 1}).structured_content["total_nodes"] == 6  # still in memory
    assert "deleted" in call("delete_session", {"session_id": sid}).content[0].text
    assert "Session not found" in error_text(call("delete_session", {"session_id": sid}))
    assert call("list_sessions").structured_content["count"] == 0


def test_default_session_is_used_when_the_id_is_omitted(files):
    sid = session()
    assert not call("load_model", files).is_error
    assert call("list_sessions").structured_content["sessions"][0] == {
        **call("list_sessions").structured_content["sessions"][0], "session_id": sid, "has_model": True, "is_default": True}


def test_the_methods_resource_and_session_views(files):
    sid = session("views")

    def read(uri):
        async def run():
            async with Client(mcp) as client:
                return (await client.read_resource(uri)).contents[0].text

        return asyncio.run(run())

    methods = read("docs://profile/personalization_methods")
    assert "rates_advanced" in methods and "Cohort runs" not in methods
    assert "No model loaded" in read(f"profile://session/{sid}/model")
    assert not call("load_model", {"session_id": sid, **files}).is_error
    assert "6 (1 input, 1 constant, 4 regulated)" in read(f"profile://session/{sid}/model")
    assert "No profiles loaded" in read(f"profile://session/{sid}/profiles")
    assert not call("load_profile", {"session_id": sid, "name": "m", "kind": "mutants", "csv_text": ",X\nP1,1\n"}).is_error
    assert "**m** (mutants): 1 patients" in read(f"profile://session/{sid}/profiles")
    assert "No cohort run or screen yet" in read(f"profile://session/{sid}/runs")

    async def read_unknown():
        async with Client(mcp) as client:
            with pytest.raises(Exception, match="Unknown PROFILE session"):
                await client.read_resource("profile://session/nope/model")

    asyncio.run(read_unknown())
