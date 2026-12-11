"""Show the network to the user, check changes against databases, and apply them.

Workflow (spec NeKo/specs/01-model-review.md): show -> check -> propose ->
apply -> validate -> export. Nothing here approves a model scientifically: the
validation records what the user said about one saved state.
"""

import logging
import uuid
from collections import Counter
from dataclasses import dataclass, field
from datetime import datetime, timezone
from typing import Annotated, Literal, cast

import pandas as pd
from mcp.server.mcpserver.exceptions import ResourceNotFoundError
from mcp.types import CallToolResult
from pydantic import Field, model_validator

from mcp_biomodelling_servers.artifact_manager import safe_artifact_path
from mcp_biomodelling_servers.structured_outputs import (
    StructuredOutputModel,
    structured_report,
)

from ..app import mcp, tool
from ..contracts import (
    DESTRUCTIVE_NON_IDEMPOTENT_CLOSED,
    IDEMPOTENT_CLOSED,
    NON_IDEMPOTENT_CLOSED,
    NON_IDEMPOTENT_OPEN,
    READ_ONLY_OPEN,
    NonEmptyString,
)
from ..services import interaction_lookup as db
from ..services import pubmed
from ..services.network_rendering import render_svg
from ..services.validation import ValidationStatus, validation_status
from ..session_manager import session_manager
from ..src.helpers import _export_dir, _invalidate, requires_network

logger = logging.getLogger(__name__)

Text = Annotated[str, Field(min_length=1, max_length=2000, pattern=r".*\S.*")]
Gene = Annotated[str, Field(min_length=1, max_length=256, pattern=r".*\S.*")]
Pmid = Annotated[str, Field(pattern=r"^[1-9][0-9]{0,15}$")]
Effect = Literal["stimulation", "inhibition", "bimodal", "form complex", "undefined"]
Database = Literal["omnipath", "signor"]
DEFAULT_DATABASES: list[Database] = ["omnipath", "signor"]

_MAX_PROPOSALS = 10
_MAX_CANDIDATES = 50
_PMIDS_SHOWN = 10
_ASSERTION = "User assertion (not supported by databases)"


# ── Outputs ──────────────────────────────────────────────────────────────────


class ReviewEdge(StructuredOutputModel):
    number: int
    source: str
    target: str
    effect: str
    database: str | None
    pmid_count: int
    pmids: list[str]
    origin: str


class ShowNetworkResult(StructuredOutputModel):
    server: Literal["NeKo"] = "NeKo"
    session_id: str
    network_id: str
    state_id: int | None
    image_uri: str | None
    image_path: str | None
    image_error: str | None = None
    total_node_count: int
    nodes: list[str]
    total_edge_count: int
    offset: int
    edges: list[ReviewEdge]
    validation: ValidationStatus


class DatabaseEvidence(StructuredOutputModel):
    database: str
    sign: str
    resources: list[str]
    pmid_count: int
    pmids: list[str]
    direct: bool | None = None


class PmidCheck(StructuredOutputModel):
    pmid: str
    status: Literal["found", "missing", "unchecked"]
    title: str | None = None


class PairCheck(StructuredOutputModel):
    edge_number: int | None = None
    source: str
    target: str
    effect: str | None
    verdict: str
    evidence: list[DatabaseEvidence]
    reverse_direction: list[DatabaseEvidence]
    unavailable: list[str]
    pmid_checks: list[PmidCheck] = Field(default_factory=list)


class CheckInteractionsResult(StructuredOutputModel):
    server: Literal["NeKo"] = "NeKo"
    session_id: str
    network_id: str
    state_id: int | None
    checked_count: int
    verdict_counts: dict[str, int]
    offset: int
    results: list[PairCheck]


class ProposedEdge(StructuredOutputModel):
    action: Literal["add", "set_effect", "remove", "move"]
    check: PairCheck


class Candidate(StructuredOutputModel):
    candidate: int
    check: PairCheck


class ProposedChange(StructuredOutputModel):
    change: int
    operation: str
    description: str
    needs_confirmation: bool
    notes: list[str]
    edges: list[ProposedEdge]
    candidates: list[Candidate]


class ProposeCurationResult(StructuredOutputModel):
    server: Literal["NeKo"] = "NeKo"
    session_id: str
    network_id: str
    state_id: int
    proposal_id: str
    needs_confirmation: list[int]
    changes: list[ProposedChange]


class ApplyCurationResult(StructuredOutputModel):
    server: Literal["NeKo"] = "NeKo"
    session_id: str
    network_id: str
    previous_state_id: int
    state_id: int
    applied: list[str]
    details_uri: str


class RecordValidationResult(StructuredOutputModel):
    server: Literal["NeKo"] = "NeKo"
    session_id: str
    network_id: str
    state_id: int
    statement: str
    recorded_at: str


# ── Inputs ───────────────────────────────────────────────────────────────────


class PairQuery(StructuredOutputModel):
    source: Gene
    target: Gene
    effect: Effect | None = None


class EdgeSpec(StructuredOutputModel):
    source: Gene
    target: Gene
    effect: Effect
    pmids: list[Pmid] = Field(default_factory=list, max_length=20)


class CurationChange(StructuredOutputModel):
    operation: Literal[
        "add_edge", "set_effect", "remove_edge", "add_node", "remove_node", "replace_node"
    ]
    source: Gene | None = None
    target: Gene | None = None
    effect: Effect | None = None
    pmids: list[Pmid] = Field(default_factory=list, max_length=20)
    gene: Gene | None = None
    edges: list[EdgeSpec] = Field(default_factory=list, max_length=20)
    old: Gene | None = None
    new: Gene | None = None
    rationale: Text | None = None

    @model_validator(mode="after")
    def fields_match_operation(self):
        needed = {
            "add_edge": {"source", "target", "effect"},
            "set_effect": {"source", "target", "effect"},
            "remove_edge": {"source", "target"},
            "add_node": {"gene"},
            "remove_node": {"gene"},
            "replace_node": {"old", "new"},
        }[self.operation]
        given = {name for name in ("source", "target", "effect", "gene", "old", "new")
                 if getattr(self, name) is not None}
        if given != needed:
            raise ValueError(f"{self.operation} takes exactly {sorted(needed)}; got {sorted(given)}.")
        if self.edges and self.operation != "add_node":
            raise ValueError("edges is only used by add_node.")
        if self.pmids and self.operation not in ("add_edge", "set_effect"):
            raise ValueError("pmids is only used by add_edge and set_effect.")
        return self


# ── Network access ───────────────────────────────────────────────────────────


def translate_gene(name: str) -> tuple[str, str]:
    """(identifier, symbol) for a gene that is not in the network."""
    from neko.core.tools import mapping_node_identifier

    complex_string, symbol, uniprot = mapping_node_identifier(name)
    return uniprot or name, complex_string or symbol or name


def _text(value) -> str | None:
    if value is None or (not isinstance(value, str) and pd.isna(value)):
        return None
    return str(value) or None


def _symbols(network) -> dict[str, str]:
    """Identifier -> display symbol for every node."""
    result = {}
    for _, row in network.nodes.iterrows():
        symbol, identifier = _text(row.get("Genesymbol")), _text(row.get("Uniprot"))
        if identifier or symbol:
            result[cast(str, identifier or symbol)] = cast(str, symbol or identifier)
    return result


def _find_node(name: str, symbols: dict[str, str]) -> str | None:
    if name in symbols:
        return name
    matches = [i for i, symbol in symbols.items() if symbol.casefold() == name.casefold()]
    if len(matches) > 1:
        raise ValueError(f"{name!r} matches several nodes; use the UniProt ID.")
    return matches[0] if matches else None


def _require_node(name: str, symbols: dict[str, str]) -> str:
    identifier = _find_node(name, symbols)
    if identifier is None:
        raise ValueError(f"{name!r} is not a node of this network.")
    return identifier


def _edge_rows(network) -> list[dict]:
    return network.edges.to_dict("records")


def _review_edges(network) -> list[ReviewEdge]:
    symbols = _symbols(network)
    edges = []
    for number, row in enumerate(_edge_rows(network), start=1):
        value = row.get("Provenance")
        provenance: dict = value if isinstance(value, dict) else {}
        edits = provenance.get("edits") or []
        original = provenance.get("original") or {}
        origin = provenance.get("origin") or "unknown"
        if edits:
            citations = edits[-1].get("evidence", {}).get("citations", [])
            origin = ("user assertion" if any(c.startswith(_ASSERTION) for c in citations)
                      else "manual")
        pmids = db.parse_pmids(row.get("References"))
        edges.append(ReviewEdge(
            number=number,
            source=symbols.get(row["source"], str(row["source"])),
            target=symbols.get(row["target"], str(row["target"])),
            effect=_text(row.get("Effect")) or "undefined",
            database=original.get("database_name"),
            pmid_count=len(pmids), pmids=pmids[:5], origin=origin,
        ))
    return edges


def _state_id(network) -> int | None:
    value = getattr(network, "current_state_id", None)
    return value if type(value) is int else None


def _require_state(sess, network, expected_network_id: str, expected_state_id: int) -> None:
    if expected_network_id != sess.network_id:
        raise ValueError("stale_network: the session's network has been replaced.")
    if expected_state_id != _state_id(network):
        raise ValueError("stale_state: the network changed; look at it again with show_network.")


def _cache(sess) -> db.LookupCache:
    if sess.lookup_cache is None:
        sess.lookup_cache = db.LookupCache()
    return sess.lookup_cache


def _evidence(record: db.Record) -> DatabaseEvidence:
    return DatabaseEvidence(
        database=record.database, sign=record.sign, resources=list(record.resources),
        pmid_count=len(record.pmids), pmids=list(record.pmids[:_PMIDS_SHOWN]),
        direct=record.direct,
    )


def _pair_check(report: db.PairReport, symbols: dict[str, str], effect: str | None,
                *, verdict: str | None = None, number: int | None = None) -> PairCheck:
    return PairCheck(
        edge_number=number,
        source=symbols.get(report.source, report.source),
        target=symbols.get(report.target, report.target),
        effect=effect,
        verdict=verdict or db.verdict(report, effect),
        evidence=[_evidence(r) for r in report.records],
        reverse_direction=[] if report.records else [_evidence(r) for r in report.reverse],
        unavailable=report.unavailable,
    )


def _describe(check: PairCheck) -> str:
    found = "; ".join(
        f"{e.database}: {e.sign}"
        + (f" [{', '.join(e.resources[:4])}]" if e.resources else "")
        + f", {e.pmid_count} PMID(s)"
        for e in check.evidence
    )
    if not found and check.reverse_direction:
        found = "only the reverse direction: " + ", ".join(
            f"{e.database} {e.sign}" for e in check.reverse_direction)
    if check.unavailable:
        found += f" (unavailable: {', '.join(check.unavailable)})"
    label = f"#{check.edge_number} " if check.edge_number else ""
    return (f"{label}{check.source} -> {check.target} ({check.effect or 'any sign'}): "
            f"{check.verdict}. {found}").strip()


# ── Show ─────────────────────────────────────────────────────────────────────


def _image_name(network_id: str, state_id) -> str:
    return f"network.{network_id}.{state_id}.svg"


@tool(
    title="Show network for review",
    annotations=IDEMPOTENT_CLOSED,
    structured_output=True,
)
@requires_network
def show_network(
    session_id: Annotated[NonEmptyString | None, Field(description="Session ID; omit to use the active/default session.")] = None,
    highlight_nodes: Annotated[list[Gene], Field(max_length=100, description="Nodes to highlight in the image.")] = [],  # noqa: B006
    highlight_edges: Annotated[list[int], Field(max_length=100, description="Edge numbers to highlight; needs expected_state_id.")] = [],  # noqa: B006
    expected_state_id: Annotated[int | None, Field(ge=0, description="State the edge numbers refer to.")] = None,
    offset: Annotated[int, Field(ge=0, description="First edge of the table page.")] = 0,
    max_rows: Annotated[int, Field(ge=1, le=100, description="Edges per page.")] = 100,
    *, sess=None, network=None,
) -> Annotated[CallToolResult, ShowNetworkResult]:
    """Draw the network (SVG) and list its numbered edges, for the user to review.

    Show the image and the table to the user and ask what to change. Edge
    numbers are valid for the returned state_id only.
    """
    state_id = _state_id(network)
    if highlight_edges and expected_state_id != state_id:
        raise ValueError("stale_state: edge numbers need expected_state_id of the current state.")
    symbols = _symbols(network)
    edges = _review_edges(network)
    marked = {_require_node(n, symbols) for n in highlight_nodes}

    image_uri = image_path = image_error = None
    try:
        svg = render_svg(
            sorted(symbols.values()),
            [(e.number, e.source, e.target, e.effect) for e in edges],
            highlight_nodes={symbols[i] for i in marked}, highlight_edges=highlight_edges,
        )
        path = safe_artifact_path(_export_dir(sess.session_id), _image_name(sess.network_id, state_id))
        path.write_text(svg, encoding="utf-8")
        image_path = str(path)
        image_uri = f"neko://session/{sess.session_id}/network/{sess.network_id}/{state_id}.svg"
    except Exception as exc:  # noqa: BLE001 - the table is still useful without a drawing
        logger.warning("Could not draw the network", exc_info=True)
        image_error = str(exc)

    page = edges[offset:offset + max_rows]
    payload = ShowNetworkResult(
        session_id=sess.session_id, network_id=sess.network_id, state_id=state_id,
        image_uri=image_uri, image_path=image_path, image_error=image_error,
        total_node_count=len(symbols), nodes=sorted(symbols.values())[:100],
        total_edge_count=len(edges), offset=offset, edges=page,
        validation=validation_status(sess, state_id),
    )
    table = "\n".join(
        f"| {e.number} | {e.source} | {e.target} | {e.effect} | {e.origin} | {e.pmid_count} |"
        for e in page
    )
    text = (
        f"Network state {state_id}: {len(symbols)} nodes, {len(edges)} edges. "
        f"Validation: {payload.validation.status}.\n"
        + (f"Image: {image_path} ({image_uri})\n" if image_path else f"No image: {image_error}\n")
        + f"Nodes: {', '.join(payload.nodes)}\n\n"
        "| # | Source | Target | Effect | Origin | PMIDs |\n|---|---|---|---|---|---|\n"
        f"{table}"
    )
    return structured_report(text, payload)


@mcp.resource(
    uri="neko://session/{session_id}/network/{network_id}/{state_id}.svg",
    name="Network image", mime_type="image/svg+xml",
)
def network_image_resource(session_id: str, network_id: str, state_id: str) -> str:
    """The drawing made by show_network for one network state."""
    try:
        with session_manager.existing_session_scope(session_id) as sess:
            if sess.network_id != network_id or not state_id.isdigit():
                raise ResourceNotFoundError("No image for this network state.")
            path = safe_artifact_path(_export_dir(sess.session_id), _image_name(network_id, state_id))
            if not path.is_file():
                raise ResourceNotFoundError("Call show_network to draw this state first.")
            return path.read_text(encoding="utf-8")
    except KeyError as exc:
        raise ResourceNotFoundError(f"NeKo session not found: {session_id}") from exc


# ── Check ────────────────────────────────────────────────────────────────────


@tool(
    title="Check interactions in databases",
    annotations=READ_ONLY_OPEN,
    structured_output=True,
)
@requires_network
def check_interactions(
    session_id: Annotated[NonEmptyString | None, Field(description="Session ID; omit to use the active/default session.")] = None,
    pairs: Annotated[list[PairQuery], Field(max_length=100, description="Directed pairs to look up, each with the sign to test if any.")] = [],  # noqa: B006
    existing: Annotated[Literal["none", "all"] | list[int], Field(description="Also audit edges already in the network: 'all', or edge numbers from show_network. Only when the user asks.")] = "none",
    expected_state_id: Annotated[int | None, Field(ge=0, description="Required with edge numbers.")] = None,
    databases: Annotated[list[Database], Field(min_length=1, max_length=2, description="Databases to query.")] = DEFAULT_DATABASES,
    verify_pmids: Annotated[bool, Field(description="Check the returned PMIDs on PubMed and add their titles.")] = True,
    offset: Annotated[int, Field(ge=0, description="First result of the page.")] = 0,
    max_rows: Annotated[int, Field(ge=1, le=100, description="Results per page.")] = 25,
    *, sess=None, network=None,
) -> Annotated[CallToolResult, CheckInteractionsResult]:
    """Look up interactions in OmniPath and SIGNOR. Changes nothing.

    Verdicts: supported, sign_conflict, contested (databases disagree),
    not_found, unavailable.
    """
    symbols = _symbols(network)
    state_id = _state_id(network)
    queries: list[tuple[int | None, str, str, str | None]] = []
    for pair in pairs:
        ids = []
        for name in (pair.source, pair.target):
            identifier = _find_node(name, symbols)
            if identifier is None:
                identifier, symbol = translate_gene(name)
                symbols.setdefault(identifier, symbol)
            ids.append(identifier)
        queries.append((None, ids[0], ids[1], pair.effect))
    if existing != "none":
        rows = _edge_rows(network)
        if existing == "all":
            numbers = list(range(1, len(rows) + 1))
        else:
            if expected_state_id != state_id:
                raise ValueError("stale_state: edge numbers need expected_state_id of the current state.")
            numbers = existing
        for number in numbers:
            if not 1 <= number <= len(rows):
                raise ValueError(f"There is no edge number {number}.")
            row = rows[number - 1]
            queries.append((number, row["source"], row["target"], _text(row.get("Effect"))))
    if not queries:
        raise ValueError("Give pairs, or existing='all' or edge numbers.")

    reports = db.lookup([(s, t) for _, s, t, _ in queries], dict.fromkeys(databases), _cache(sess))
    checks = [
        _pair_check(report, symbols, effect, number=number)
        for report, (number, _, _, effect) in zip(reports, queries, strict=True)
    ]
    counts = Counter(c.verdict for c in checks)
    # Problems first, so a long audit shows them on the first page.
    checks.sort(key=lambda c: c.verdict == "supported")
    page = checks[offset:offset + max_rows]
    if verify_pmids:
        statuses = pubmed.check_pmids(
            [p for c in page for e in c.evidence for p in e.pmids], sess.pubmed_cache)
        for check in page:
            check.pmid_checks = [
                PmidCheck(pmid=p, **statuses[p])
                for p in dict.fromkeys(p for e in check.evidence for p in e.pmids)
            ]
    payload = CheckInteractionsResult(
        session_id=sess.session_id, network_id=sess.network_id, state_id=state_id,
        checked_count=len(checks), verdict_counts=dict(counts), offset=offset, results=page,
    )
    summary = ", ".join(f"{verdict}: {n}" for verdict, n in counts.items())
    lines = []
    for check in page:
        lines.append(_describe(check))
        missing = [p.pmid for p in check.pmid_checks if p.status == "missing"]
        if missing:
            lines.append(f"  PMIDs unknown to PubMed: {', '.join(missing)}")
    return structured_report(f"Checked {len(checks)} pair(s). {summary}\n" + "\n".join(lines), payload)


# ── Propose ──────────────────────────────────────────────────────────────────


@dataclass
class _Action:
    """One step of a change, resolved to identifiers."""

    kind: str  # add, set_effect, remove_edge, add_node, remove_node, move
    source: str = ""
    target: str = ""
    effect: str = ""
    verdict: str = "supported"
    records: list = field(default_factory=list)
    user_pmids: list = field(default_factory=list)


@dataclass
class _Plan:
    number: int
    operation: str
    description: str
    rationale: str
    actions: list[_Action] = field(default_factory=list)
    candidates: list[_Action] = field(default_factory=list)
    new_node: tuple[str, str] | None = None  # identifier, symbol
    old_node: str | None = None


class _Planner:
    """Walks the changes over a virtual copy of the network."""

    def __init__(self, sess, network):
        self.sess, self.network = sess, network
        self.symbols = _symbols(network)
        self.edges: dict[tuple[str, str], str] = {
            (row["source"], row["target"]): _text(row.get("Effect")) or "undefined"
            for row in _edge_rows(network)
        }
        self.names = dict(self.symbols)  # also keeps removed and new nodes

    def report(self, source: str, target: str) -> db.PairReport:
        return db.lookup([(source, target)], DEFAULT_DATABASES, _cache(self.sess))[0]

    def new_gene(self, name: str, notes: list[str]) -> tuple[str, str]:
        identifier, symbol = translate_gene(name)
        _, known, unavailable = db.neighbours(identifier, set(), DEFAULT_DATABASES, _cache(self.sess))
        check_node = getattr(self.network, "check_node", None)
        in_resource = bool(check_node and check_node(identifier))
        if not in_resource:
            if not known:
                raise ValueError(
                    f"{name!r} is unknown to the network's database"
                    + (f"; unavailable: {', '.join(unavailable)}" if unavailable
                       else ", OmniPath and SIGNOR")
                    + ". It cannot be added."
                )
            notes.append(f"{symbol} is not in the database this network was built from; "
                         "it is added because OmniPath or SIGNOR knows it.")
        self.names[identifier] = symbol
        return identifier, symbol

    def edge_action(self, kind: str, source: str, target: str, effect: str, user_pmids=()):
        report = self.report(source, target)
        action = _Action(kind, source, target, effect, db.verdict(report, effect),
                         report.records, list(user_pmids))
        check = _pair_check(report, self.names, effect, verdict=action.verdict)
        return action, check

    def plan(self, number: int, change: CurationChange):
        operation, notes = change.operation, []
        # CurationChange.fields_match_operation guarantees what each branch reads.
        source_name, target_name = change.source or "", change.target or ""
        effect_name, gene = change.effect or "", change.gene or ""
        edges: list[ProposedEdge] = []
        candidates: list[Candidate] = []
        plan = _Plan(number, operation, "", change.rationale or "Requested by the user")

        def add(action_check, shown: Literal["add", "move"] | Literal["set_effect"]):
            action, check = action_check
            plan.actions.append(action)
            edges.append(ProposedEdge(action=shown, check=check))

        if operation in ("add_edge", "set_effect"):
            source = _require_node(source_name, self.symbols)
            target = _require_node(target_name, self.symbols)
            current = self.edges.get((source, target))
            if operation == "add_edge" and current is not None:
                raise ValueError(f"Change {number}: this edge exists; use set_effect.")
            if operation == "set_effect" and current is None:
                raise ValueError(f"Change {number}: no such edge; use add_edge.")
            kind: Literal["add", "set_effect"] = (
                "add" if operation == "add_edge" else "set_effect")
            add(self.edge_action(kind, source, target, effect_name, change.pmids), kind)
            self.edges[(source, target)] = effect_name
            if current == effect_name:
                notes.append("The edge already has this effect.")
            plan.description = (f"{operation} {self.names[source]} -> {self.names[target]}: "
                                f"{effect_name}" + (f" (now {current})" if current else ""))
        elif operation == "remove_edge":
            source = _require_node(source_name, self.symbols)
            target = _require_node(target_name, self.symbols)
            if (source, target) not in self.edges:
                raise ValueError(f"Change {number}: no such edge.")
            effect = self.edges.pop((source, target))
            _, check = self.edge_action("remove_edge", source, target, effect)
            plan.actions.append(_Action("remove_edge", source, target))
            edges.append(ProposedEdge(action="remove", check=check))
            plan.description = f"remove edge {self.names[source]} -> {self.names[target]}"
        elif operation == "remove_node":
            node = _require_node(gene, self.symbols)
            for pair in [p for p in self.edges if node in p]:
                _, check = self.edge_action("remove_edge", *pair, self.edges.pop(pair))
                edges.append(ProposedEdge(action="remove", check=check))
            plan.actions.append(_Action("remove_node", node))
            plan.description = f"remove node {self.symbols.pop(node)} and its {len(edges)} edge(s)"
        elif operation == "add_node":
            if _find_node(gene, self.symbols) is not None:
                raise ValueError(f"Change {number}: {gene!r} is already a node.")
            node, symbol = self.new_gene(gene, notes)
            others = set(self.symbols)
            self.symbols[node] = symbol
            plan.new_node = (node, symbol)
            plan.actions.append(_Action("add_node", node))
            for spec in change.edges:
                source = _require_node(spec.source, self.symbols)
                target = _require_node(spec.target, self.symbols)
                if node not in (source, target):
                    raise ValueError(f"Change {number}: every edge must involve {symbol}.")
                add(self.edge_action("add", source, target, spec.effect, spec.pmids), "add")
                self.edges[(source, target)] = spec.effect
            reports, _, unavailable = db.neighbours(node, others, DEFAULT_DATABASES, _cache(self.sess))
            named = {(a.source, a.target) for a in plan.actions}
            reports = [r for r in reports if (r.source, r.target) not in named]
            for report in reports[:_MAX_CANDIDATES]:
                effect = db.consensus_sign(report)
                disagree = len({r.sign for r in report.records} - {"undefined"}) > 1
                verdict = "contested" if disagree else "supported"
                plan.candidates.append(_Action("add", report.source, report.target, effect,
                                               verdict, report.records))
                candidates.append(Candidate(
                    candidate=len(plan.candidates),
                    check=_pair_check(report, self.names, effect, verdict=verdict),
                ))
            if len(reports) > _MAX_CANDIDATES:
                notes.append(f"Only {_MAX_CANDIDATES} of {len(reports)} candidate edges are listed.")
            if unavailable:
                notes.append(f"Candidates may be missing: {', '.join(unavailable)} unavailable.")
            if not reports and not change.edges:
                notes.append("No database edge with the existing nodes; name the edges to add.")
            plan.description = f"add node {symbol}"
        else:  # replace_node
            old = _require_node(change.old or "", self.symbols)
            new = _find_node(change.new or "", self.symbols)
            if new == old:
                raise ValueError(f"Change {number}: old and new are the same node.")
            if new is None:
                new, symbol = self.new_gene(change.new or "", notes)
                self.symbols[new] = symbol
                plan.new_node = (new, symbol)
                plan.actions.append(_Action("add_node", new))
            plan.rationale = (f"replace {self.names[old]} -> {self.names[new]}"
                              + (f": {change.rationale}" if change.rationale else ""))
            for pair in [p for p in self.edges if old in p]:
                effect = self.edges.pop(pair)
                source, target = (new if end == old else end for end in pair)
                if (source, target) in self.edges:
                    notes.append(f"{self.names[source]} -> {self.names[target]} exists already "
                                 "and is kept as it is.")
                    continue
                add(self.edge_action("add", source, target, effect), "move")
                self.edges[(source, target)] = effect
            plan.actions.append(_Action("remove_node", old))
            plan.old_node = old
            plan.description = f"replace node {self.symbols.pop(old)} by {self.names[new]}"

        needs = any(a.kind in ("add", "set_effect") and a.verdict != "supported"
                    for a in plan.actions)
        return plan, ProposedChange(
            change=number, operation=operation, description=plan.description,
            needs_confirmation=needs, notes=notes, edges=edges, candidates=candidates,
        )


@tool(
    title="Propose network changes",
    annotations=NON_IDEMPOTENT_OPEN,
    structured_output=True,
)
@requires_network
def propose_curation(
    changes: Annotated[list[CurationChange], Field(min_length=1, max_length=20, description="Changes the user asked for, applied in order.")],
    expected_network_id: Annotated[NonEmptyString, Field(description="Network identity returned by show_network.")],
    expected_state_id: Annotated[int, Field(ge=0, strict=True, description="State returned by show_network.")],
    session_id: Annotated[NonEmptyString, Field(description="Session owning the network.")],
    *, sess=None, network=None,
) -> Annotated[CallToolResult, ProposeCurationResult]:
    """Check the user's changes against OmniPath and SIGNOR. Applies nothing.

    Report each verdict to the user. For every change listed in
    needs_confirmation, ask the user to confirm it in their own words before
    apply_curation; never write the confirmation yourself.
    """
    _require_state(sess, network, expected_network_id, expected_state_id)
    planner = _Planner(sess, network)
    plans, shown = [], []
    for number, change in enumerate(changes, start=1):
        plan, output = planner.plan(number, change)
        plans.append(plan)
        shown.append(output)
    proposal_id = uuid.uuid4().hex
    sess.proposals[proposal_id] = {
        "network_id": sess.network_id, "state_id": expected_state_id, "plans": plans,
    }
    while len(sess.proposals) > _MAX_PROPOSALS:
        sess.proposals.pop(next(iter(sess.proposals)))
    needs = [c.change for c in shown if c.needs_confirmation]
    payload = ProposeCurationResult(
        session_id=sess.session_id, network_id=sess.network_id, state_id=expected_state_id,
        proposal_id=proposal_id, needs_confirmation=needs, changes=shown,
    )
    lines = [f"Proposal {proposal_id} (nothing applied yet)."]
    for change in shown:
        flag = " NEEDS CONFIRMATION" if change.needs_confirmation else ""
        lines.append(f"{change.change}. {change.description}{flag}")
        lines += [f"   {edge.action}: {_describe(edge.check)}" for edge in change.edges]
        lines += [f"   candidate {c.candidate}: {_describe(c.check)}" for c in change.candidates]
        lines += [f"   note: {note}" for note in change.notes]
    return structured_report("\n".join(lines), payload)


# ── Apply ────────────────────────────────────────────────────────────────────


def _evidence_for(action: _Action, quote: str | None) -> dict:
    found = "; ".join(f"{r.database}: {r.sign}" for r in action.records) or "no record"
    if action.verdict == "supported":
        pmids = [*action.user_pmids, *(p for r in action.records for p in r.pmids)]
        citations = [
            f"Database record: {r.database} ({', '.join(r.resources) or 'no resource named'})"[:2000]
            for r in action.records
        ]
        summary = f"Supported by databases ({found})."
    else:
        pmids = action.user_pmids
        citations = [f"{_ASSERTION}: {quote}"]
        summary = f"Database verdict: {action.verdict} ({found})."
    return {"summary": summary, "pmids": list(dict.fromkeys(pmids))[:20],
            "citations": citations[:10]}


def _node_id(network, identifier: str, symbol: str) -> str | None:
    symbols = _symbols(network)
    return identifier if identifier in symbols else _find_node(symbol, symbols)


def _add_node(network, identifier: str, symbol: str) -> str:
    if network.add_node(symbol) is False:
        network.add_node(symbol, from_sif=True)
    actual = _node_id(network, identifier, symbol)
    if actual is None:
        raise RuntimeError(f"NeKo did not add the node {symbol}.")
    return actual


def _has_edge(network, source: str, target: str) -> bool:
    return bool(((network.edges["source"] == source) & (network.edges["target"] == target)).any())


def _run_plan(network, plan: _Plan, accepted: list[_Action], quote: str | None,
              renamed: dict[str, str], applied: list[str]) -> None:
    def name(identifier: str) -> str:
        return _symbols(network).get(identifier, identifier)

    for action in [*plan.actions, *accepted]:
        source = renamed.get(action.source, action.source)
        target = renamed.get(action.target, action.target)
        if action.kind == "add_node":
            assert plan.new_node is not None  # set with every add_node action
            identifier, symbol = plan.new_node
            renamed[identifier] = _add_node(network, identifier, symbol)
            applied.append(f"added node {symbol}")
        elif action.kind == "remove_node":
            symbol = name(source)
            network.remove_node(source)
            if source in _symbols(network):
                raise RuntimeError(f"NeKo did not remove the node {symbol}.")
            applied.append(f"removed node {symbol}")
        elif action.kind == "remove_edge":
            network.remove_edge(source, target)
            if _has_edge(network, source, target):
                raise RuntimeError(f"NeKo did not remove {name(source)} -> {name(target)}.")
            applied.append(f"removed {name(source)} -> {name(target)}")
        else:
            network.edit_interactions(
                [{"operation": action.kind, "source": source, "target": target,
                  "effect": action.effect, "rationale": plan.rationale,
                  "evidence": _evidence_for(action, quote)}],
                expected_state_id=network.current_state_id,
            )
            applied.append(
                f"{'added' if action.kind == 'add' else 'set'} {name(source)} -> {name(target)}: "
                f"{action.effect}" + ("" if action.verdict == "supported" else " (user assertion)")
            )


@tool(
    title="Apply proposed network changes",
    annotations=DESTRUCTIVE_NON_IDEMPOTENT_CLOSED,
    structured_output=True,
)
@requires_network
def apply_curation(
    proposal_id: Annotated[NonEmptyString, Field(description="From propose_curation.")],
    session_id: Annotated[NonEmptyString, Field(description="Session owning the network.")],
    confirmations: Annotated[dict[int, Text], Field(description="For each change needing confirmation: change number -> the user's own words.")] = {},  # noqa: B006
    accepted_suggestions: Annotated[dict[int, list[int]], Field(description="For add_node: change number -> candidate numbers the user chose.")] = {},  # noqa: B006
    *, sess=None, network=None,
) -> Annotated[CallToolResult, ApplyCurationResult]:
    """Apply a proposal, completely or not at all.

    Call only after the user agreed to the proposal.
    """
    proposal = sess.proposals.get(proposal_id)
    if proposal is None:
        raise ValueError("Unknown proposal_id; call propose_curation again.")
    _require_state(sess, network, proposal["network_id"], proposal["state_id"])
    plans: list[_Plan] = proposal["plans"]
    unknown = (set(confirmations) | set(accepted_suggestions)) - {p.number for p in plans}
    if unknown:
        raise ValueError(f"The proposal has no change {sorted(unknown)}.")

    chosen: dict[int, list[_Action]] = {}
    for plan in plans:
        numbers = list(dict.fromkeys(accepted_suggestions.get(plan.number, [])))
        if any(not 1 <= n <= len(plan.candidates) for n in numbers):
            raise ValueError(f"Change {plan.number}: unknown candidate number.")
        chosen[plan.number] = [plan.candidates[n - 1] for n in numbers]
        dropped = {a.source for later in plans if later.number > plan.number
                   for a in later.actions if a.kind == "remove_node"}
        if any({a.source, a.target} & dropped for a in chosen[plan.number]):
            raise ValueError(
                f"Change {plan.number}: an accepted candidate edge touches a node that a later "
                "change removes or replaces, so it would be lost. Apply those changes in "
                "separate proposals.")
        if plan.operation == "add_node" and len(plan.actions) == 1 and not numbers:
            raise ValueError(
                f"Change {plan.number}: accept candidate edges or name edges for the new node.")
        unsupported = any(
            a.kind in ("add", "set_effect") and a.verdict != "supported"
            for a in [*plan.actions, *chosen[plan.number]]
        )
        if unsupported and plan.number not in confirmations:
            raise ValueError(
                f"Change {plan.number} is not supported by the databases; it needs the user's "
                "own words in confirmations."
            )

    start = proposal["state_id"]
    renamed: dict[str, str] = {}
    applied: list[str] = []
    limit = sess.get_history_max_states()
    set_limit = getattr(network, "set_max_history", None)
    if limit is not None and set_limit:
        set_limit(None)  # keep the starting state until the batch is done
    try:
        for plan in plans:
            _run_plan(network, plan, chosen[plan.number], confirmations.get(plan.number),
                      renamed, applied)
    except Exception as exc:
        network.checkout(start)
        raise RuntimeError(f"Nothing was applied: {exc}") from exc
    finally:
        _invalidate(sess)
        if limit is not None and set_limit:
            set_limit(limit)
    sess.proposals.clear()
    payload = ApplyCurationResult(
        session_id=sess.session_id, network_id=sess.network_id, previous_state_id=start,
        state_id=network.current_state_id, applied=applied,
        details_uri=f"neko://session/{sess.session_id}/history/{sess.network_id}/{network.current_state_id}",
    )
    text = (f"Applied; the network is now at state {payload.state_id}.\n- " + "\n- ".join(applied)
            + "\nShow the new network to the user with show_network.")
    return structured_report(text, payload)


# ── Validate ─────────────────────────────────────────────────────────────────


@tool(
    title="Record the user's validation",
    annotations=NON_IDEMPOTENT_CLOSED,
    structured_output=True,
)
@requires_network
def record_validation(
    statement: Annotated[str, Field(min_length=1, max_length=2000, pattern=r".*\S.*", description="The user's own words. Never write this for them.")],
    expected_network_id: Annotated[NonEmptyString, Field(description="Network identity returned by show_network.")],
    expected_state_id: Annotated[int, Field(ge=0, strict=True, description="The state the user looked at.")],
    session_id: Annotated[NonEmptyString, Field(description="Session owning the network.")],
    *, sess=None, network=None,
) -> RecordValidationResult:
    """Record that the user validated this network state. Does not change the network."""
    _require_state(sess, network, expected_network_id, expected_state_id)
    sess.validation = {
        "network_id": sess.network_id, "state_id": expected_state_id, "statement": statement,
        "recorded_at": datetime.now(timezone.utc).isoformat(),
    }
    return RecordValidationResult(
        session_id=sess.session_id, network_id=sess.network_id, state_id=expected_state_id,
        statement=statement, recorded_at=sess.validation["recorded_at"],
    )
