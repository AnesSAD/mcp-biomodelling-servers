"""Previewing what one rule change does, before anything is simulated (spec 12, seam S3).

The preview reads the profiles the change would produce; AC-3 says a rerun then changes
only what it listed. The tests check that against the profiles themselves, not against
the preview's own bookkeeping.
"""
from dataclasses import replace
from pathlib import Path

import pandas as pd
import pytest

from PROFILE.services.interpret import interpret
from PROFILE.services.model import load_model
from PROFILE.services.preview import preview_rule_change
from PROFILE.services.profiles import read_mapping
from PROFILE.services.rules import ready_made_rules

DATA = Path(__file__).parent / "data" / "profile"
OMICS = DATA / "omics"


@pytest.fixture(scope="module")
def model():
    return load_model(DATA / "Fumia2013.bnd", DATA / "Fumia2013.cfg")


@pytest.fixture(scope="module")
def mapping():
    return read_mapping(OMICS / "mapping.txt")  # AKT is AKT1 + AKT2, CyclinD is CCND1-3


def rule(rule_id, enabled=True):
    return replace(next(r for r in ready_made_rules() if r.id == rule_id), enabled=enabled)


@pytest.fixture
def inputs(tmp_path):
    maf = tmp_path / "mutations.txt"
    maf.write_text(
        "Hugo_Symbol\tTumor_Sample_Barcode\tVariant_Classification\tMA:protein.change\tSIFT\tPolyPhen\n"
        # P1: AKT2 truncated (0 with the truncating rule), AKT1 predicted damaging (1 with the driver rule)
        "AKT2\tP1\tNonsense_Mutation\tR1*\t\t\n"
        "AKT1\tP1\tMissense_Mutation\tE17K\tdeleterious(0)\t\n"
        # P2: only the AKT1 missense: no call today, a 1 with the driver rule
        "AKT1\tP2\tMissense_Mutation\tE17K\tdeleterious(0)\t\n"
        # P3: nothing the driver rule can see
        "TP53\tP3\tNonsense_Mutation\tR213*\t\t\n"
    )
    drivers = tmp_path / "drivers.csv"
    drivers.write_text("Invented\ngene;oncogene q-value;tsg q-value\nAKT1;0.0;0.9\n")
    oncokb = tmp_path / "oncokb.txt"
    oncokb.write_text("Gene\tAlteration\tMutation Effect\n")
    return {"mutations_path": maf, "drivers_path": drivers, "oncokb_path": oncokb}


def test_the_preview_lists_the_patients_and_nodes_a_rule_would_change(model, mapping, inputs):
    preview = preview_rule_change(
        model, [rule("truncating")], rule("driver_oncogene"), mapping=mapping, **inputs
    )

    assert preview.rule_id == "driver_oncogene"
    assert preview.patients == ["P1", "P2"]
    assert preview.nodes == ["AKT"]
    rows = preview.node_changes.set_index(["patient", "node"])
    assert rows.loc[("P1", "AKT"), "before"] == 0.0
    assert pd.isna(rows.loc[("P1", "AKT"), "after"])  # AKT1 says 1, AKT2 says 0
    assert pd.isna(rows.loc[("P2", "AKT"), "before"])
    assert rows.loc[("P2", "AKT"), "after"] == 1.0


def test_a_node_left_missing_because_its_genes_disagree_is_reported(model, mapping, inputs):
    preview = preview_rule_change(
        model, [rule("truncating")], rule("driver_oncogene"), mapping=mapping, **inputs
    )

    assert preview.stays_na[["patient", "node"]].values.tolist() == [["P1", "AKT"]]
    assert preview.stays_na["genes"].tolist() == ["AKT1=1, AKT2=0"]


def test_a_rerun_changes_only_the_patients_the_preview_listed(model, mapping, inputs):
    rules = [rule("truncating")]
    changed = rule("driver_oncogene")
    preview = preview_rule_change(model, rules, changed, mapping=mapping, **inputs)

    before = interpret(model, rules=rules, mapping=mapping, **inputs).profile.frame
    after = interpret(model, rules=[*rules, changed], mapping=mapping, **inputs).profile.frame

    differs = ~((before == after) | (before.isna() & after.isna()))
    assert sorted(differs.index[differs.any(axis=1)]) == preview.patients
    assert "P3" not in preview.patients
    assert before.loc["P3"].equals(after.loc["P3"])


def test_switching_a_rule_off_previews_the_reverse(model, mapping, inputs):
    rules = [rule("truncating"), rule("driver_oncogene")]

    preview = preview_rule_change(model, rules, rule("driver_oncogene", enabled=False), mapping=mapping, **inputs)

    assert preview.patients == ["P1", "P2"]
    rows = preview.node_changes.set_index(["patient", "node"])
    assert rows.loc[("P2", "AKT"), "before"] == 1.0
    assert pd.isna(rows.loc[("P2", "AKT"), "after"])
    assert preview.calls == 2  # what the rule makes when it is on, from the side where it applies


def test_a_rule_whose_calls_are_all_overridden_changes_nothing_and_says_so(model, mapping, tmp_path):
    maf = tmp_path / "mutations.txt"
    maf.write_text(
        "Hugo_Symbol\tTumor_Sample_Barcode\tVariant_Classification\tMA:protein.change\n"
        "TP53\tP1\tNonsense_Mutation\tR213*\n"
    )
    oncokb = tmp_path / "oncokb.txt"
    oncokb.write_text("Gene\tAlteration\tMutation Effect\nTP53\tR213*\tGain-of-function\n")  # Tier 1 says 1

    preview = preview_rule_change(
        model, [], rule("truncating"), mapping=mapping, mutations_path=maf, oncokb_path=oncokb
    )

    assert (preview.calls, preview.applied, preview.overridden) == (1, 0, 1)
    assert preview.patients == [] and preview.nodes == []
    assert preview.node_changes.empty and preview.gene_changes.empty


def test_a_rule_that_is_not_in_the_set_yet_is_added(model, mapping, inputs):
    preview = preview_rule_change(model, [], rule("truncating"), mapping=mapping, **inputs)

    assert preview.patients == ["P1", "P3"]
    assert (preview.calls, preview.applied) == (2, 2)


def test_a_pending_rule_previews_as_having_no_effect(model, mapping, inputs):
    pending = replace(rule("truncating"), status="pending")

    preview = preview_rule_change(model, [], pending, mapping=mapping, **inputs)

    assert preview.patients == [] and preview.calls == 0
