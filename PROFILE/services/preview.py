"""Previewing what one rule change does, before anything is simulated (spec 12, RU-9).

A preview builds the profile with and without the change and reports the difference: the
calls the rule makes, which of them are used, the genes, nodes and patients that change, and
the nodes that stay missing because their genes disagree. Nothing is simulated.
"""
from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np
import pandas as pd

from .interpret import Interpretation, interpret
from .model import LoadedModel
from .profiles import GeneMapping
from .rules import Rule


@dataclass(frozen=True)
class RulePreview:
    rule_id: str
    calls: int  # calls the rule makes, from the side where it applies
    applied: int  # of those, the ones that are used
    overridden: int  # of those, the ones Tier 1 or a mutation value beat
    gene_changes: pd.DataFrame  # patient, gene, before, after
    node_changes: pd.DataFrame  # patient, node, before, after
    stays_na: pd.DataFrame  # patient, node, genes: a node left missing because its genes disagree

    @property
    def patients(self) -> list[str]:
        return sorted(set(self.node_changes["patient"]))

    @property
    def nodes(self) -> list[str]:
        return sorted(set(self.node_changes["node"]))


def _changes(before: pd.DataFrame, after: pd.DataFrame, axis: str) -> pd.DataFrame:
    left, right = before.align(after, join="outer")
    different = ~((left == right) | (left.isna() & right.isna()))
    rows = np.argwhere(different.to_numpy())
    return pd.DataFrame(
        {
            "patient": [left.index[i] for i, _ in rows],
            axis: [left.columns[j] for _, j in rows],
            "before": [left.iat[i, j] for i, j in rows],
            "after": [right.iat[i, j] for i, j in rows],
        },
        columns=["patient", axis, "before", "after"],
    )


def _disagreements(
    after: Interpretation, changed_genes: pd.DataFrame, mapping: GeneMapping | None
) -> pd.DataFrame:
    """Nodes with a gene that changed, left missing because their called genes include a 0 and a 1."""
    found = []
    if mapping is not None:
        touched = {(row.patient, row.gene) for row in changed_genes.itertuples()}
        nodes = after.profile.frame
        for node, genes in mapping.genes_by_node.items():
            present = [g for g in genes if g in after.gene_table.columns]
            if node not in nodes.columns or not present:
                continue
            for patient in sorted({p for p, g in touched if g in present}):
                called = after.gene_table.loc[patient, present].dropna()
                if pd.isna(nodes.loc[patient, node]) and set(called) == {0.0, 1.0}:
                    found.append((patient, node, ", ".join(f"{g}={int(v)}" for g, v in called.items())))
    return pd.DataFrame(found, columns=["patient", "node", "genes"])


def preview_rule_change(
    model: LoadedModel,
    rules: Sequence[Rule],
    changed: Rule,
    *,
    mapping: GeneMapping | None = None,
    **inputs,
) -> RulePreview:
    """What replacing (or adding) the rule ``changed`` would do to the profile.

    ``inputs`` are the data files given to :func:`~.interpret.interpret`.
    """
    after_rules = [changed if rule.id == changed.id else rule for rule in rules]
    if all(rule.id != changed.id for rule in rules):
        after_rules.append(changed)
    before = interpret(model, rules=list(rules), mapping=mapping, **inputs)
    after = interpret(model, rules=after_rules, mapping=mapping, **inputs)

    gene_changes = _changes(before.gene_table, after.gene_table, "gene")
    node_changes = _changes(before.profile.frame, after.profile.frame, "node")

    shown = after if changed.applies else before  # a rule switched off is described by what it did
    own = shown.calls[shown.calls["rule_id"] == changed.id] if changed.applies or any(
        r.id == changed.id and r.applies for r in rules
    ) else shown.calls.iloc[0:0]
    applied = int(own["applied"].sum())
    return RulePreview(
        rule_id=changed.id,
        calls=len(own),
        applied=applied,
        overridden=len(own) - applied,
        gene_changes=gene_changes,
        node_changes=node_changes,
        stays_na=_disagreements(after, gene_changes, mapping),
    )
