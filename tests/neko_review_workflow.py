"""Model review on the real NeKo library, executed in a fresh interpreter.

Synthetic data only: the databases and the identifier service are replaced.
"""

import asyncio
import os
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace

import neko.core.network as library
import pandas as pd
from mcp import Client

if not hasattr(library.Network, "history_dict"):
    sys.exit(77)

from mcp_biomodelling_servers.handoff import load_handoff_manifest  # noqa: E402
from NeKo import server  # noqa: E402
from NeKo.services import interaction_lookup as db  # noqa: E402
from NeKo.session_manager import session_manager  # noqa: E402
from NeKo.tools import review  # noqa: E402


def rows(*edges):
    return pd.DataFrame([{
        "source": "ID:" + a, "target": "ID:" + b, "is_directed": True,
        "is_stimulation": True, "is_inhibition": False, "form_complex": False,
        "references": str(100 + i),
    } for i, (a, b) in enumerate(edges)])


async def workflow(directory):
    os.environ["MCP_BIOMODELLING_ARTIFACT_ROOT"] = str(directory)
    library.mapping_node_identifier = lambda x: [
        None, x.removeprefix("ID:"), x if x.startswith("ID:") else "ID:" + x,
    ]
    library.check_gene_list_format = lambda _: True
    resources = rows(("A", "B"), ("B", "C"), ("C", "D"))
    server.signor = lambda: SimpleNamespace(build=lambda: None, interactions=resources)
    # E exists only in the "live" database, not in the network's own table.
    live = rows(("A", "B"), ("B", "C"), ("C", "D"), ("E", "B"))
    db.query_omnipath = lambda identifiers: live
    db.query_signor = lambda: live.iloc[0:0]
    review.translate_gene = lambda name: ("ID:" + name, name)
    sid = session_manager.create_session()

    async with Client(server.mcp) as client:
        async def call(name, **kwargs):
            result = await client.call_tool(name, {"session_id": sid, **kwargs})
            assert not result.is_error, (name, result.content)
            return result.structured_content

        async def identity():
            status = await call("status")
            return {"expected_network_id": status["network_id"], "expected_state_id": status["state_id"]}

        await call("create_network", list_of_initial_genes=["A", "B", "C"],
                   database="signor", max_len=1, consensus=False)
        network = session_manager.get_session(sid).network
        await call("set_network_history_limit", max_states=2)

        proposal = await call("propose_curation", changes=[
            {"operation": "set_effect", "source": "A", "target": "B", "effect": "inhibition"},
            {"operation": "add_node", "gene": "E"},
            {"operation": "replace_node", "old": "C", "new": "D"},
        ], **await identity())
        assert proposal["needs_confirmation"] == [1, 3], proposal
        before = network.edges.to_dict("records"), network.nodes.to_dict("records")

        # A failure half way leaves the network as it was.
        remove_node = network.remove_node
        network.remove_node = lambda name: (_ for _ in ()).throw(ValueError("injected"))
        arguments = {"proposal_id": proposal["proposal_id"], "accepted_suggestions": {2: [1]},
                     "confirmations": {1: "fixture words", 3: "fixture words"}}
        failed = await client.call_tool("apply_curation", {"session_id": sid, **arguments})
        assert failed.is_error and "Nothing was applied" in failed.content[0].text, failed.content
        network.remove_node = remove_node
        assert (network.edges.to_dict("records"), network.nodes.to_dict("records")) == before

        # The rollback returned to the proposal's state, so it can be applied.
        applied = await call("apply_curation", **arguments)
        assert applied["state_id"] == network.current_state_id
        symbols = set(network.nodes["Genesymbol"])
        assert symbols == {"A", "B", "D", "E"}, symbols
        pairs = {(r["source"], r["target"]): r["Effect"] for r in network.edges.to_dict("records")}
        assert pairs["ID:A", "ID:B"] == "inhibition"
        assert pairs["ID:B", "ID:D"] == "stimulation"
        assert pairs["ID:E", "ID:B"] == "stimulation", pairs

        shown = await call("show_network")
        assert shown["image_error"] is None
        await call("record_validation", statement="Fixture validation", **await identity())

        handoff = await call("export_neko_handoff", biological_context="Synthetic fixture",
                             output_nodes=["D"])
        assert "validation_warning" not in handoff
        manifest_path = Path(handoff["manifest_file"]["path"])
        manifest = load_handoff_manifest(manifest_path)
        assert manifest.schema_version == "2.2" and manifest.curation_file is not None
        assert manifest.user_validation.state_id == manifest.history_state_id

        await call("edit_interactions", **await identity(), edits=[{
            "operation": "set_effect", "source": "B", "target": "D", "effect": "inhibition",
            "rationale": "Synthetic late change",
            "evidence": {"summary": "Synthetic", "citations": ["Synthetic publication fixture"]}}])
        late = await call("export_neko_handoff", biological_context="Synthetic fixture",
                          artifact_prefix="late")
        assert "changed after" in late["validation_warning"]

        from MaBoSS import server as boolean
        async with Client(boolean.mcp) as boolean_client:
            bsid = boolean.session_manager.create_session()
            imported = await boolean_client.call_tool(
                "import_neko_handoff", {"session_id": bsid, "manifest_path": str(manifest_path)})
            assert not imported.is_error, imported.content
            assert "Fixture validation" in imported.content[0].text
            exported = await boolean_client.call_tool(
                "export_maboss_handoff",
                {"session_id": bsid, "target_cell_type": "tumour", "include_result": False})
            assert not exported.is_error, exported.content
            load_handoff_manifest(exported.structured_content["manifest_file"]["path"])
        print("REAL_NEKO_REVIEW_OK")


with TemporaryDirectory() as root:
    asyncio.run(workflow(Path(root)))
