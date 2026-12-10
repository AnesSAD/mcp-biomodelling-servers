"""Regulatory graph derived from MaBoSS node logic (spec 01).

Each regulator of a node gets one role:

* ``activator``: switching the regulator ON never switches the node OFF;
* ``inhibitor``: switching the regulator ON never switches the node ON;
* ``dual``: both can happen (non-monotone logic, e.g. XOR).

Roles are read from the truth table of the node's logic, so redundant but
equivalent writings such as ``(A & !B) | (A & B)`` do not create fake dual
regulators, and a variable that does not change the result is not a regulator.
Logic with more than ``MAX_FUNCTIONAL_VARIABLES`` variables falls back to the
signs of each occurrence (``!`` parity), which marks any variable that occurs
with both signs as dual.

The ``.reggraph`` override uses the format of sysbio-curie/PROFILE, (c) 2018
Computational Systems Biology of Cancer at Institut Curie, BSD 3-Clause: see
``PROFILE/LICENSE-PROFILE``.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import Literal

from mcp_biomodelling_servers.boolean_readouts import NAME

MAX_FUNCTIONAL_VARIABLES = 20
ACTIVATION = "+"
INHIBITION = "-"
Method = Literal["functional", "syntactic", "reggraph"]
Signs = dict[str, set[str]]
Node = tuple  # ("var", name) | ("const", 0|1) | ("not", n) | ("and"|"or"|"xor", [n...])

_TOKEN = re.compile(rf"\s*(?:({NAME})|([01])|(!|&&?|\|\|?|\^|\(|\)))")
# MaBoSS also accepts word operators, in any case (NeKo writes them in capitals).
_WORD_OPERATORS = {"and": "&", "or": "|", "xor": "^", "not": "!"}


class LogicSyntaxError(ValueError):
    """The node logic uses syntax this parser does not understand."""


def _tokenize(logic: str) -> list[str]:
    tokens: list[str] = []
    position = 0
    text = logic.strip()
    while position < len(text):
        match = _TOKEN.match(text, position)
        if match is None or match.end() == position:
            raise LogicSyntaxError(f"unexpected text at {text[position:position + 12]!r}")
        name = match.group(1)
        if name is not None:
            tokens.append(_WORD_OPERATORS.get(name.lower(), name))
        else:
            tokens.append(match.group(2) or match.group(3))
        position = match.end()
    return tokens


def parse_logic(logic: str) -> Node:
    """Parse ``logic`` into a small tree. Precedence: ``!`` > ``&`` > ``^`` > ``|``."""
    tokens = _tokenize(logic)
    position = 0

    def peek() -> str | None:
        return tokens[position] if position < len(tokens) else None

    def advance() -> str:
        nonlocal position
        token = tokens[position]
        position += 1
        return token

    def unary() -> Node:
        token = peek()
        if token is None:
            raise LogicSyntaxError("incomplete expression")
        advance()
        if token == "!":
            return ("not", unary())
        if token == "(":
            inner = or_expression()
            if peek() != ")":
                raise LogicSyntaxError("unbalanced parentheses")
            advance()
            return inner
        if token in ("0", "1"):
            return ("const", int(token))
        if re.fullmatch(NAME, token):
            return ("var", token)
        raise LogicSyntaxError(f"unexpected token {token!r}")

    def chain(kind: str, operators: tuple[str, ...], operand) -> Node:
        operands = [operand()]
        while peek() in operators:
            advance()
            operands.append(operand())
        return operands[0] if len(operands) == 1 else (kind, operands)

    def and_expression() -> Node:
        return chain("and", ("&", "&&"), unary)

    def xor_expression() -> Node:
        return chain("xor", ("^",), and_expression)

    def or_expression() -> Node:
        return chain("or", ("|", "||"), xor_expression)

    tree = or_expression()
    if position != len(tokens):
        raise LogicSyntaxError(f"unexpected token {tokens[position]!r}")
    return tree


def variables(tree: Node) -> list[str]:
    found: set[str] = set()

    def walk(node: Node) -> None:
        if node[0] == "var":
            found.add(node[1])
        elif node[0] == "not":
            walk(node[1])
        elif node[0] in ("and", "or", "xor"):
            for child in node[1]:
                walk(child)

    walk(tree)
    return sorted(found)


def _flip(signs: Signs) -> Signs:
    swap = {ACTIVATION: INHIBITION, INHIBITION: ACTIVATION}
    return {name: {swap[sign] for sign in kinds} for name, kinds in signs.items()}


def occurrence_signs(tree: Node) -> Signs:
    """Signs of each variable's occurrences; XOR operands count both ways."""
    kind = tree[0]
    if kind == "var":
        return {tree[1]: {ACTIVATION}}
    if kind == "const":
        return {}
    if kind == "not":
        return _flip(occurrence_signs(tree[1]))
    merged: Signs = {}
    for child in tree[1]:
        for name, kinds in occurrence_signs(child).items():
            merged.setdefault(name, set()).update(kinds)
    if kind == "xor":
        merged = {name: {ACTIVATION, INHIBITION} for name in merged}
    return merged


def regulator_signs(logic: str) -> Signs:
    """Signs of every variable occurrence in ``logic`` (the syntactic view)."""
    return occurrence_signs(parse_logic(logic))


def _bit_masks(names: list[str]) -> tuple[dict[str, int], int, int]:
    """Truth-table bit vectors: bit ``k`` of ``masks[v]`` is v's value in row ``k``."""
    count = len(names)
    rows = 1 << count
    full = (1 << rows) - 1
    masks = {}
    for index, name in enumerate(names):
        width = 1 << (index + 1)
        block = ((1 << (1 << index)) - 1) << (1 << index)
        masks[name] = block * (full // ((1 << width) - 1))
    return masks, rows, full


def _evaluate(tree: Node, masks: dict[str, int], full: int) -> int:
    kind = tree[0]
    if kind == "var":
        return masks[tree[1]]
    if kind == "const":
        return full if tree[1] else 0
    if kind == "not":
        return full ^ _evaluate(tree[1], masks, full)
    values = [_evaluate(child, masks, full) for child in tree[1]]
    result = values[0]
    for value in values[1:]:
        result = {"and": result & value, "or": result | value, "xor": result ^ value}[kind]
    return result


def functional_signs(tree: Node, names: list[str]) -> Signs:
    """Role of each variable from the truth table; irrelevant variables are omitted."""
    masks, rows, full = _bit_masks(names)
    function = _evaluate(tree, masks, full)
    roles: Signs = {}
    for index, name in enumerate(names):
        shift = 1 << index
        off_rows = full ^ masks[name]  # rows where this variable is 0
        when_off = function & off_rows
        when_on = (function >> shift) & off_rows  # same row with the variable ON
        switches_off = when_off & ~when_on  # turning ON turns the node OFF
        switches_on = when_on & ~when_off  # turning ON turns the node ON
        kinds = set()
        if switches_on:
            kinds.add(ACTIVATION)
        if switches_off:
            kinds.add(INHIBITION)
        if kinds:
            roles[name] = kinds
    return roles


@dataclass(frozen=True)
class Regulation:
    """Regulators of one node, split by role."""

    activators: tuple[str, ...] = ()
    inhibitors: tuple[str, ...] = ()
    dual: tuple[str, ...] = ()
    method: Method = "functional"

    @property
    def regulators(self) -> tuple[str, ...]:
        return tuple(sorted({*self.activators, *self.inhibitors, *self.dual}))


def _regulation_from(signs: Signs, method: Method) -> Regulation:
    return Regulation(
        activators=tuple(sorted(n for n, k in signs.items() if k == {ACTIVATION})),
        inhibitors=tuple(sorted(n for n, k in signs.items() if k == {INHIBITION})),
        dual=tuple(sorted(n for n, k in signs.items() if len(k) == 2)),
        method=method,
    )


def regulation_of(node: str, logic: str) -> Regulation:
    """Return the regulators of ``node``, which is one of them if its own value matters.

    An input ``X`` therefore activates itself, as in the original PROFILE's ``.reggraph``
    files: ``rates_advanced`` counts these self-regulations.
    """
    tree = parse_logic(logic)
    names = variables(tree)
    if len(names) <= MAX_FUNCTIONAL_VARIABLES:
        signs = functional_signs(tree, names)
        method: Method = "functional"
    else:
        signs = occurrence_signs(tree)
        method = "syntactic"
    return _regulation_from(signs, method)


@dataclass
class RegulatoryGraph:
    """Regulation of every node, and where it came from."""

    source: str  # "logic" or "reggraph"
    by_node: dict[str, Regulation] = field(default_factory=dict)
    unparsed: dict[str, str] = field(default_factory=dict)  # node -> reason

    def dead_ends(self, nodes: list[str]) -> list[str]:
        """Nodes that no other node depends on (candidate outputs)."""
        used = {r for node, regulation in self.by_node.items() for r in regulation.regulators if r != node}
        return [name for name in nodes if name not in used]


def graph_from_logic(rules: dict[str, str]) -> RegulatoryGraph:
    graph = RegulatoryGraph(source="logic")
    for node, logic in rules.items():
        try:
            graph.by_node[node] = regulation_of(node, logic)
        except LogicSyntaxError as exc:
            graph.unparsed[node] = str(exc)
    return graph


_REGGRAPH_ACTIONS = {"->": ACTIVATION, "-|": INHIBITION}


def graph_from_reggraph(text: str, nodes: list[str]) -> RegulatoryGraph:
    """Parse the original ``target action player`` format (``->`` or ``-|``).

    A node that is both an activator and an inhibitor of one target is dual.
    A line such as ``X -> X`` makes ``X`` its own regulator. Every node of the
    model gets an entry, empty when it has no regulators.
    """
    known = set(nodes)
    signs: dict[str, Signs] = {node: {} for node in nodes}
    for number, raw in enumerate(text.splitlines(), start=1):
        line = raw.strip()
        if not line or line.startswith(("#", "//")):
            continue
        parts = line.split()
        if len(parts) != 3 or parts[1] not in _REGGRAPH_ACTIONS:
            raise ValueError(
                f"reggraph line {number}: expected 'target -> player' or "
                f"'target -| player', got {line!r}"
            )
        target, action, player = parts
        for name in (target, player):
            if name not in known:
                raise ValueError(f"reggraph line {number}: unknown node {name!r}")
        signs[target].setdefault(player, set()).add(_REGGRAPH_ACTIONS[action])
    graph = RegulatoryGraph(source="reggraph")
    for node, node_signs in signs.items():
        graph.by_node[node] = _regulation_from(node_signs, "reggraph")
    return graph
