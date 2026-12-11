"""Model review: database verdicts, proposals, confirmations and validation.

OmniPath, SIGNOR and PubMed are replaced by canned tables; no network is used.
"""

import pandas as pd
import pytest

from NeKo.services import interaction_lookup as db
from NeKo.services import pubmed
from NeKo.tools import review
from tests.test_neko_mcp_errors import (
    _call_tool,
    _clear_sessions,
    _create_session,
    _list_tools,
    _read_resource,
    _run,
    session_manager,
)

REVIEW_TOOLS = (
    "show_network", "check_interactions", "propose_curation",
    "apply_curation", "record_validation",
)


def row(source, target, stimulation=False, inhibition=False, references="", resources="DB"):
    return {"source": source, "target": target, "is_stimulation": stimulation,
            "is_inhibition": inhibition, "consensus_stimulation": stimulation,
            "consensus_inhibition": inhibition, "references": references, "sources": resources}


OMNIPATH = [
    row("A", "B", stimulation=True, references="SignaLink3:11;SignaLink3:12", resources="SignaLink3"),
    row("B", "C", inhibition=True, references="X:21"),
    row("A", "C", stimulation=True, references="X:31"),
    row("D", "A", stimulation=True, references="X:41"),
    row("B", "D", inhibition=True, references="X:51"),
    row("E", "B", stimulation=True, references="X:61"),
]
SIGNOR = [
    row("B", "C", inhibition=True, references="21; 22"),
    row("A", "C", inhibition=True, references="32"),
    row("D", "A", stimulation=True, references="41"),
]


@pytest.fixture(autouse=True)
def databases(monkeypatch):
    _clear_sessions()
    monkeypatch.setattr(db, "query_omnipath", lambda ids: pd.DataFrame(OMNIPATH))
    monkeypatch.setattr(db, "query_signor", lambda: pd.DataFrame(SIGNOR))
    monkeypatch.setattr(pubmed, "fetch_summaries", lambda pmids: {
        p: ({"error": "cannot get document summary"} if p == "999" else {"title": f"Paper {p}"})
        for p in pmids
    })
    monkeypatch.setattr(review, "translate_gene", lambda name: (name.upper(), name.upper()))
    yield
    _clear_sessions()


class FakeNetwork:
    """The parts of neko.core.network.Network that the review tools use."""

    database_name = "OmniPath"

    def __init__(self, nodes="ABC", edges=(("A", "B", "stimulation"), ("B", "C", "inhibition")),
                 resources="ABCDE"):
        self.nodes = pd.DataFrame([{"Genesymbol": n, "Uniprot": n} for n in nodes])
        self.edges = pd.DataFrame(
            [{"source": s, "target": t, "Effect": e, "References": "11;12", "Provenance": None}
             for s, t, e in edges])
        self.resources_nodes = set(resources)
        self.states = []
        self.current_state_id = -1
        self.edits = []
        self._save()

    def _save(self):
        self.states.append((self.nodes.copy(), self.edges.copy()))
        self.current_state_id = len(self.states) - 1

    def checkout(self, state_id):
        self.nodes, self.edges = (f.copy() for f in self.states[state_id])
        self.current_state_id = state_id

    def convert_edgelist_into_genesymbol(self):
        return self.edges.copy()

    def check_node(self, name):
        return name in self.resources_nodes

    def add_node(self, name, from_sif=False):
        if name not in self.resources_nodes and not from_sif:
            return False
        self.nodes.loc[len(self.nodes)] = {"Genesymbol": name, "Uniprot": name}
        self._save()
        return True

    def remove_node(self, name):
        self.nodes = self.nodes[self.nodes.Uniprot != name].reset_index(drop=True)
        self.edges = self.edges[(self.edges.source != name) & (self.edges.target != name)]
        self._save()

    def remove_edge(self, source, target):
        self.edges = self.edges[~((self.edges.source == source) & (self.edges.target == target))]
        self._save()

    def edit_interactions(self, edits, expected_state_id=None):
        assert expected_state_id == self.current_state_id
        for edit in edits:
            self.edits.append(edit)
            keep = self.edges[~((self.edges.source == edit["source"])
                                & (self.edges.target == edit["target"]))]
            provenance = {"origin": "manual", "edits": [edit]}
            self.edges = pd.concat([keep, pd.DataFrame([{
                "source": edit["source"], "target": edit["target"], "Effect": edit["effect"],
                "References": ";".join(edit["evidence"]["pmids"]), "Provenance": provenance,
            }])], ignore_index=True)
        self._save()

    def pairs(self):
        return {(r.source, r.target): r.Effect for r in self.edges.itertuples()}


def session(network=None):
    network = network or FakeNetwork()
    sid = _create_session(network)
    return sid, network


def ids(sid, network):
    return {"session_id": sid, "expected_state_id": network.current_state_id,
            "expected_network_id": session_manager.get_session(sid).network_id}


def call(name, **arguments):
    result = _run(_call_tool(name, arguments))
    assert not result.is_error, result.content[0].text
    return result.structured_content


def refused(name, **arguments):
    result = _run(_call_tool(name, arguments))
    assert result.is_error, result.content[0].text
    return result.content[0].text


def propose(sid, network, *changes):
    return call("propose_curation", changes=list(changes), **ids(sid, network))


def test_review_tools_are_registered_with_a_sign_of_what_they_change():
    tools = {t.name: t for t in _run(_list_tools()).tools}
    assert set(REVIEW_TOOLS) <= set(tools)
    assert tools["check_interactions"].annotations.read_only_hint
    assert tools["apply_curation"].annotations.destructive_hint


def test_show_numbers_edges_and_serves_the_drawing():
    sid, _ = session()
    data = call("show_network", session_id=sid)
    assert [(e["number"], e["source"], e["target"], e["effect"]) for e in data["edges"]] == [
        (1, "A", "B", "stimulation"), (2, "B", "C", "inhibition")]
    assert data["edges"][0]["pmids"] == ["11", "12"]
    assert data["validation"]["status"] == "never_validated"
    assert data["image_error"] is None
    image = _run(_read_resource(data["image_uri"])).contents[0].text
    assert "<svg" in image and "#cf222e" in image


@pytest.mark.parametrize("pair,effect,verdict", [
    (("A", "B"), "stimulation", "supported"),
    (("A", "B"), "inhibition", "sign_conflict"),
    (("A", "C"), "stimulation", "contested"),
    (("C", "A"), "stimulation", "not_found"),
    (("A", "B"), None, "supported"),
])
def test_verdicts(pair, effect, verdict):
    sid, _ = session()
    data = call("check_interactions", session_id=sid,
                pairs=[{"source": pair[0], "target": pair[1], "effect": effect}])
    assert data["results"][0]["verdict"] == verdict


def test_unreachable_database_is_never_reported_as_not_found(monkeypatch):
    def offline(*args):
        raise OSError("offline")

    monkeypatch.setattr(db, "query_omnipath", offline)
    monkeypatch.setattr(db, "query_signor", offline)
    sid, _ = session()
    result = call("check_interactions", session_id=sid,
                  pairs=[{"source": "A", "target": "B"}])["results"][0]
    assert result["verdict"] == "unavailable"
    assert result["unavailable"] == ["omnipath", "signor"]


def test_audit_checks_existing_edges_and_flags_unknown_pmids(monkeypatch):
    rows = [row("A", "B", inhibition=True, references="X:999;X:11")]
    monkeypatch.setattr(db, "query_omnipath", lambda i: pd.DataFrame(rows))
    sid, _ = session()
    data = call("check_interactions", session_id=sid, existing="all", databases=["omnipath"])
    assert data["verdict_counts"] == {"sign_conflict": 1, "not_found": 1}
    statuses = {p["pmid"]: p["status"] for p in data["results"][0]["pmid_checks"]}
    assert statuses == {"999": "missing", "11": "found"}


def test_edge_numbers_need_the_state_they_were_shown_with():
    sid, network = session()
    assert "stale_state" in refused("check_interactions", session_id=sid, existing=[1])
    call("check_interactions", session_id=sid, existing=[1],
         expected_state_id=network.current_state_id)


def test_unsupported_sign_needs_the_users_words_and_is_recorded():
    sid, network = session()
    proposal = propose(sid, network, {
        "operation": "set_effect", "source": "A", "target": "B", "effect": "inhibition"})
    assert proposal["needs_confirmation"] == [1]
    assert network.pairs()["A", "B"] == "stimulation"
    arguments = {"session_id": sid, "proposal_id": proposal["proposal_id"]}
    assert "own words" in refused("apply_curation", **arguments)
    call("apply_curation", confirmations={1: "I know this from my lab"}, **arguments)
    assert network.pairs()["A", "B"] == "inhibition"
    assert network.edits[0]["evidence"]["citations"] == [
        "User assertion (not supported by databases): I know this from my lab"]
    assert network.edits[0]["evidence"]["pmids"] == []
    shown = call("show_network", session_id=sid)
    assert [e["origin"] for e in shown["edges"] if e["source"] == "A"] == ["user assertion"]


def test_contested_addition_asks_and_removal_does_not():
    sid, network = session()
    proposal = propose(sid, network, {
        "operation": "add_edge", "source": "A", "target": "C", "effect": "stimulation",
        "pmids": ["77"]})
    assert proposal["needs_confirmation"] == [1]  # SIGNOR says the opposite
    proposal = propose(sid, network, {
        "operation": "remove_edge", "source": "A", "target": "B"})
    assert proposal["needs_confirmation"] == []
    assert proposal["changes"][0]["edges"][0]["check"]["verdict"] == "supported"
    call("apply_curation", session_id=sid, proposal_id=proposal["proposal_id"])
    assert ("A", "B") not in network.pairs()


def test_add_node_offers_database_edges_for_the_user_to_pick():
    sid, network = session()
    proposal = propose(sid, network, {"operation": "add_node", "gene": "D"})
    candidates = proposal["changes"][0]["candidates"]
    assert [(c["check"]["source"], c["check"]["target"]) for c in candidates] == [
        ("B", "D"), ("D", "A")]
    arguments = {"session_id": sid, "proposal_id": proposal["proposal_id"]}
    assert "accept candidate" in refused("apply_curation", **arguments)
    call("apply_curation", accepted_suggestions={1: [2]}, **arguments)
    assert network.pairs()["D", "A"] == "stimulation"
    assert ("B", "D") not in network.pairs()
    assert network.edits[-1]["evidence"]["pmids"] == ["41"]


def test_new_gene_outside_the_networks_database():
    sid, network = session(FakeNetwork(resources="ABC"))
    proposal = propose(sid, network, {"operation": "add_node", "gene": "D"})
    assert "is added because" in proposal["changes"][0]["notes"][0]
    call("apply_curation", session_id=sid, proposal_id=proposal["proposal_id"],
         accepted_suggestions={1: [1]})
    assert "D" in set(network.nodes.Uniprot)
    assert "cannot be added" in refused(
        "propose_curation", changes=[{"operation": "add_node", "gene": "ZZZ"}], **ids(sid, network))


def test_replace_moves_every_edge_and_checks_it_again():
    sid, network = session()
    proposal = propose(sid, network, {"operation": "replace_node", "old": "A", "new": "E"})
    moved = proposal["changes"][0]["edges"]
    assert [(m["action"], m["check"]["source"], m["check"]["target"], m["check"]["verdict"])
            for m in moved] == [("move", "E", "B", "supported")]
    call("apply_curation", session_id=sid, proposal_id=proposal["proposal_id"])
    assert set(network.nodes.Uniprot) == {"B", "C", "E"}
    assert network.pairs() == {("B", "C"): "inhibition", ("E", "B"): "stimulation"}
    assert network.edits[-1]["rationale"] == "replace A -> E"


def test_accepted_candidate_is_not_silently_lost_to_a_later_change():
    sid, network = session()
    proposal = propose(sid, network,
                       {"operation": "add_node", "gene": "D"},
                       {"operation": "remove_node", "gene": "B"})
    assert "separate proposals" in refused(
        "apply_curation", session_id=sid, proposal_id=proposal["proposal_id"],
        accepted_suggestions={1: [1]})
    assert set(network.nodes.Uniprot) == {"A", "B", "C"}


def test_failed_batch_leaves_the_network_as_it_was(monkeypatch):
    sid, network = session()
    proposal = propose(sid, network,
                       {"operation": "remove_edge", "source": "A", "target": "B"},
                       {"operation": "remove_node", "gene": "C"})

    def broken(name):
        raise ValueError("library failure")

    monkeypatch.setattr(network, "remove_node", broken)
    assert "Nothing was applied" in refused(
        "apply_curation", session_id=sid, proposal_id=proposal["proposal_id"])
    assert network.pairs() == {("A", "B"): "stimulation", ("B", "C"): "inhibition"}


def test_stale_proposal_is_refused():
    sid, network = session()
    proposal = propose(sid, network, {"operation": "remove_edge", "source": "A", "target": "B"})
    network.remove_edge("B", "C")
    assert "stale_state" in refused(
        "apply_curation", session_id=sid, proposal_id=proposal["proposal_id"])


@pytest.mark.parametrize("change", [
    {"operation": "add_edge", "source": "A", "target": "B", "effect": "stimulation"},
    {"operation": "set_effect", "source": "B", "target": "A", "effect": "stimulation"},
    {"operation": "remove_node", "gene": "Q"},
    {"operation": "add_node", "gene": "A"},
    {"operation": "remove_edge", "source": "A"},
])
def test_impossible_changes_are_refused_at_proposal_time(change):
    sid, network = session()
    refused("propose_curation", changes=[change], **ids(sid, network))


def test_validation_is_tied_to_one_state():
    sid, network = session()
    call("record_validation", statement="looks right", **ids(sid, network))
    assert call("show_network", session_id=sid)["validation"]["status"] == "validated"
    network.remove_edge("A", "B")
    status = call("show_network", session_id=sid)["validation"]
    assert status["status"] == "changed_since_validation"
    assert status["statement"] == "looks right"
    session_manager.get_session(sid).set_network(FakeNetwork())
    assert call("show_network", session_id=sid)["validation"]["status"] == "never_validated"


def test_pubmed_failure_leaves_pmids_unchecked(monkeypatch):
    def offline(pmids):
        raise OSError("offline")

    monkeypatch.setattr(pubmed, "fetch_summaries", offline)
    assert pubmed.check_pmids(["1"], {}) == {"1": {"status": "unchecked", "title": None}}


def test_pmids_are_read_from_both_database_formats():
    assert db.parse_pmids("SignaLink3:23331499;HPRD:11943559;HPRD:23331499") == [
        "23331499", "11943559"]
    assert db.parse_pmids("16549426; 10226025") == ["16549426", "10226025"]
    assert db.parse_pmids(None) == []


def test_omnipath_rows_are_fetched_once_per_session(monkeypatch):
    calls = []

    def query(identifiers):
        calls.append(identifiers)
        return pd.DataFrame(OMNIPATH)

    monkeypatch.setattr(db, "query_omnipath", query)
    cache = db.LookupCache()
    for _ in range(2):
        report = db.lookup([("A", "B")], ["omnipath"], cache)[0]
    assert calls == [["A", "B"]]
    assert len(report.records) == 1 and report.records[0].pmids == ("11", "12")


def test_status_reports_validation():
    sid, _ = session(FakeNetwork())
    assert call("status", session_id=sid)["validation"] == "never_validated"
