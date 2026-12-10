"""Boolean-model helpers shared by the MaBoSS and PROFILE servers.

Only public pyMaBoSS model APIs are used. Revisions fingerprint effective BND,
CFG and readout provenance; they identify models, not scientific approval.
"""
from __future__ import annotations

import hashlib
import io
import json
import re
from pathlib import Path

from .boolean_readouts import NAME, validate_boolean_rule

PARAMETER = re.compile(r"\$" + NAME)
PROVENANCE_PREFIX = "// MCP_READOUTS_V1 "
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



def print_bnd_with_readouts(sim, readouts, out):
    """Write the BND with its readout definitions, so that its checksum covers them."""
    if readouts:
        record = {"definitions": readouts, "source_model_revision": model_revision(sim, readouts)}
        print(PROVENANCE_PREFIX + json.dumps(record, sort_keys=True), file=out)
    sim.print_bnd(out=out)


def read_readouts(path, sim):
    """Return the readout definitions a BND carries, after checking them against the model."""
    records = {}
    for line in Path(path).read_text().splitlines():
        if line.startswith(PROVENANCE_PREFIX):
            if records:
                raise ValueError("Multiple readout provenance records")
            payload = json.loads(line[len(PROVENANCE_PREFIX):])
            records = payload.get("definitions", payload)
    if not isinstance(records, dict):
        raise ValueError("Invalid readout provenance")
    if not records:
        return {}
    core = set(sim.network) - set(records)
    for name, record in records.items():
        if name not in sim.network or record.get("origin") != "readout":
            raise ValueError("Readout provenance does not match the loaded model")
        if record.get("rule") != sim.network[name].logExp:
            raise ValueError("Readout rule differs from its provenance")
        validate_boolean_rule(record["rule"], core)
        if any(name in re.findall(NAME, str(sim.network[n])) for n in core):
            raise ValueError("Readout feedback into the core is prohibited")
    return records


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
