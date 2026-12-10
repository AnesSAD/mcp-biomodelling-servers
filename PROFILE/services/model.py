"""Load a generic MaBoSS model and describe it for personalization (spec 01)."""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from mcp_biomodelling_servers.boolean_model import model_revision, read_readouts

from ..external import pymaboss as maboss
from .regulation import (
    Regulation,
    RegulatoryGraph,
    graph_from_logic,
    graph_from_reggraph,
)

SETTINGS = ("max_time", "sample_count", "time_tick", "thread_count", "seed_pseudorandom")
NODE_KINDS = ("input", "constant", "regulated")


@dataclass(frozen=True)
class NodeInfo:
    name: str
    rule: str
    kind: str  # input | constant | regulated
    declared_output: bool
    has_rate_parameters: bool
    initial_probability_on: float | None
    regulation: Regulation | None  # None when the logic could not be parsed


@dataclass
class LoadedModel:
    simulation: Any  # maboss.Simulation; pyMaBoSS ships no types
    bnd_path: str
    cfg_path: str
    revision: str
    nodes: dict[str, NodeInfo]
    graph: RegulatoryGraph
    settings: dict[str, float] = field(default_factory=dict)
    # Summary readouts declared in the BND (added with MaBoSS), carried into exports.
    readouts: dict[str, dict] = field(default_factory=dict)
    # The maboss-to-profile manifest the model came from, when it did.
    source_manifest_path: str | None = None

    def names(self, *, kind: str | None = None) -> list[str]:
        return [n for n, info in self.nodes.items() if kind is None or info.kind == kind]

    @property
    def declared_outputs(self) -> list[str]:
        return [n for n, info in self.nodes.items() if info.declared_output]

    @property
    def without_rate_parameters(self) -> list[str]:
        return [n for n, info in self.nodes.items() if not info.has_rate_parameters]

    @property
    def dual_regulations(self) -> dict[str, list[str]]:
        return {
            n: list(r.dual) for n, r in self.graph.by_node.items() if r.dual
        }

    @property
    def dead_ends(self) -> list[str]:
        """Regulated nodes nothing depends on: the candidate outputs."""
        regulated = [n for n, info in self.nodes.items() if info.kind == "regulated"]
        return self.graph.dead_ends(regulated)


def node_kind(name: str, rule: str) -> str:
    """``input`` for ``logic = X;``, ``constant`` for ``logic = 0|1;``."""
    stripped = re.sub(r"[\s()]", "", rule or "")
    if stripped == name:
        return "input"
    if stripped in ("0", "1"):
        return "constant"
    return "regulated"


def _initial_probability_on(istates: dict, name: str) -> float | None:
    state = istates.get(name)
    if isinstance(state, dict) and 1 in state:
        return float(state[1])
    return None


def describe(simulation, *, reggraph_text: str | None = None) -> tuple[dict[str, NodeInfo], RegulatoryGraph]:
    network = simulation.network
    names = list(network.names)
    rules = {name: network[name].logExp or "" for name in names}
    graph = (
        graph_from_reggraph(reggraph_text, names)
        if reggraph_text is not None
        else graph_from_logic(rules)
    )
    outputs = set(network.get_output())
    istates = network.get_istate()
    parameters = simulation.param
    nodes = {
        name: NodeInfo(
            name=name,
            rule=rules[name],
            kind=node_kind(name, rules[name]),
            declared_output=name in outputs,
            has_rate_parameters=f"$u_{name}" in parameters and f"$d_{name}" in parameters,
            initial_probability_on=_initial_probability_on(istates, name),
            regulation=graph.by_node.get(name),
        )
        for name in names
    }
    return nodes, graph


def load_model(
    bnd_path: str | Path,
    cfg_path: str | Path,
    *,
    reggraph_text: str | None = None,
) -> LoadedModel:
    """Parse ``bnd_path``/``cfg_path`` and classify every node."""
    try:
        simulation = maboss.load(str(bnd_path), str(cfg_path))
    except Exception as exc:  # pyMaBoSS raises several types for malformed files
        raise RuntimeError(f"Error loading MaBoSS model: {exc}") from exc
    if not simulation or len(simulation.network) == 0:
        raise RuntimeError("The BND file defines no nodes. Check the model files.")
    nodes, graph = describe(simulation, reggraph_text=reggraph_text)
    readouts = read_readouts(bnd_path, simulation)
    return LoadedModel(
        simulation=simulation,
        bnd_path=str(bnd_path),
        cfg_path=str(cfg_path),
        revision=model_revision(simulation, readouts),
        readouts=readouts,
        nodes=nodes,
        graph=graph,
        settings={k: float(simulation.param[k]) for k in SETTINGS if k in simulation.param},
    )
