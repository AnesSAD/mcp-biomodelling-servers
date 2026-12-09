"""Boolean-model helpers shared by the MaBoSS and PROFILE servers.

Only public pyMaBoSS model APIs are used. Revisions fingerprint effective BND,
CFG and readout provenance; they identify models, not scientific approval.
"""
from __future__ import annotations

import hashlib
import io
import json
import re

from .boolean_readouts import NAME

PARAMETER = re.compile(r"\$" + NAME)
COEFFICIENT = r"(?:\$[A-Za-z_][A-Za-z_0-9]*|(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?)"
# The standard conditional rate forms, in which @logic alone gates switching.
CONDITIONAL_RATE = {
    "up": rf"(@logic\s*\?\s*)({COEFFICIENT})(\s*:\s*0(?:\.0*)?)",
    "down": rf"(@logic\s*\?\s*0(?:\.0*)?\s*:\s*)({COEFFICIENT})()",
}




def model_revision(sim, readouts=None):
    bnd = io.StringIO()
    sim.print_bnd(out=bnd)
    cfg = io.StringIO()
    sim.print_cfg(out=cfg)
    raw = json.dumps([bnd.getvalue(), cfg.getvalue(), readouts or {}], sort_keys=True)
    return hashlib.sha256(raw.encode()).hexdigest()



def inspect_nodes(sim, names, readouts=None):
    """Report expressions and referenced values, never instantaneous rates."""
    records = []
    for name in names:
        if name not in sim.network:
            raise ValueError(f"Unknown node: {name}")
        node = sim.network[name]
        expressions = {"up": str(node.rt_up), "down": str(node.rt_down)}
        refs = sorted(set(PARAMETER.findall(" ".join(expressions.values()))))
        records.append({"node": name, "rule": node.logExp,
                        "rule_limitation": rule_limitation(node.logExp, expressions),
                        "rate_expressions": expressions,
                        "parameters": {ref: sim.param[ref] for ref in refs if ref in sim.param},
                        "unresolved_parameters": [ref for ref in refs if ref not in sim.param],
                        "output": name in sim.network.get_output(),
                        "origin": "readout" if name in (readouts or {}) else "core",
                        "readout": (readouts or {}).get(name)})
    return records


def rule_limitation(rule, expressions):
    """Say when the Boolean rule alone does not describe the node's switching."""
    if not rule:
        return "No explicit Boolean logic; custom transition rates determine behavior"
    custom = [direction for direction, text in expressions.items()
              if not re.fullmatch(CONDITIONAL_RATE[direction], text.strip())]
    if custom:
        return ("Custom " + "/".join(custom) + " rate expression; the rule alone does not "
                "determine switching. Inspect rate_expressions")
    return None
