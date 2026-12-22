"""The rules file (spec 12, seam S1): ``rules.yaml`` and what makes a rule active.

A rule is active only once it has been accepted; anything added or changed in the
file by hand loads as pending (RU-8, AC-5).
"""
from dataclasses import replace
from pathlib import Path

import pytest

from PROFILE.services.interpret import interpret
from PROFILE.services.model import load_model
from PROFILE.services.profiles import read_mapping
from PROFILE.services.rules import (
    Rule,
    accept_rules,
    load_rules,
    ready_made_rules,
    save_rules,
)

DATA = Path(__file__).parent / "data" / "profile"
OMICS = DATA / "omics"

LOSS_IN_SUPPRESSORS = Rule(
    id="user_loss",
    name="Missense in RB1 is a loss",
    request="Missense mutations in RB1 should count as a loss.",
    author="agent",
    value=0,
    genes=("RB1",),
    variant_classes=("Missense_Mutation",),
    enabled=True,
)


def by_id(rules):
    return {rule.id: rule for rule in rules}


def test_without_a_file_the_ready_made_rules_are_used_and_all_are_off(tmp_path):
    rules = load_rules(tmp_path / "rules.yaml")

    assert [r.id for r in rules] == [r.id for r in ready_made_rules()]
    assert not any(r.enabled for r in rules)
    assert all(r.status == "active" for r in rules)


def test_a_saved_rule_comes_back_with_everything_but_pending_until_accepted(tmp_path):
    path = tmp_path / "rules.yaml"
    save_rules(path, [*ready_made_rules(), LOSS_IN_SUPPRESSORS])

    loaded = by_id(load_rules(path))["user_loss"]

    assert replace(loaded, status="active") == LOSS_IN_SUPPRESSORS
    assert loaded.status == "pending"

    accept_rules(path, ["user_loss"])
    assert by_id(load_rules(path))["user_loss"].status == "active"


def test_the_file_is_plain_readable_yaml(tmp_path):
    path = tmp_path / "rules.yaml"
    save_rules(path, [LOSS_IN_SUPPRESSORS])

    text = path.read_text()

    assert "Missense in RB1 is a loss" in text
    assert "Missense mutations in RB1 should count as a loss." in text
    assert "!!" not in text  # no language-specific tags


def test_a_rule_added_by_hand_is_pending(tmp_path):
    path = tmp_path / "rules.yaml"
    save_rules(path, ready_made_rules())
    path.write_text(
        path.read_text()
        + "- id: sneaky\n  name: Added outside the workbench\n  author: user\n  enabled: true\n"
        "  value: 1\n  genes: [TP53]\n"
    )

    assert by_id(load_rules(path))["sneaky"].status == "pending"


def test_changing_what_an_accepted_rule_does_makes_it_pending_again(tmp_path):
    path = tmp_path / "rules.yaml"
    save_rules(path, [LOSS_IN_SUPPRESSORS])
    accept_rules(path, ["user_loss"])

    path.write_text(path.read_text().replace("value: 0", "value: 1"))

    assert by_id(load_rules(path))["user_loss"].status == "pending"


def test_switching_a_rule_on_or_off_does_not_need_a_new_acceptance(tmp_path):
    path = tmp_path / "rules.yaml"
    save_rules(path, [LOSS_IN_SUPPRESSORS])
    accept_rules(path, ["user_loss"])

    path.write_text(path.read_text().replace("enabled: true", "enabled: false"))

    loaded = by_id(load_rules(path))["user_loss"]
    assert (loaded.enabled, loaded.status) == (False, "active")


def test_a_ready_made_rule_edited_by_hand_is_pending(tmp_path):
    path = tmp_path / "rules.yaml"
    save_rules(path, ready_made_rules())
    text = path.read_text()
    assert "value: 0" in text
    path.write_text(text.replace("value: 0", "value: 1", 1))

    statuses = {r.id: r.status for r in load_rules(path)}

    assert list(statuses.values()).count("pending") == 1


def test_a_pending_rule_has_no_effect_on_the_profile(tmp_path):
    model = load_model(DATA / "Fumia2013.bnd", DATA / "Fumia2013.cfg")
    mapping = read_mapping(OMICS / "mapping.txt")
    path = tmp_path / "rules.yaml"
    save_rules(path, [replace(r, enabled=True) for r in ready_made_rules() if r.id == "truncating"])
    pending = load_rules(path)  # nothing was accepted, and the truncating rule is the shipped one
    assert [r.status for r in pending if r.id == "truncating"] == ["active"]
    edited = [replace(r, status="pending") for r in pending]

    result = interpret(
        model, mapping=mapping, rules=edited, mutations_path=OMICS / "mutations.txt", sample_id_length=15
    )

    assert result.calls.empty
    assert result.profile.frame.isna().all().all()


@pytest.mark.parametrize(
    ("change", "message"),
    [
        ("  valeu: 1\n", "valeu.*did you mean 'value'"),
        ("  value: 2\n", "value must be 0 or 1"),
        ("  driver_role: oncogen\n", "driver_role.*oncogene"),
        ("  predictions: [SIFT:tolerated]\n", "predictions.*SIFT:deleterious"),
        ("  copy_number: 1\n", "copy_number must be 2 or -2"),
        ("  tier: 1\n", "Tier 1 is OncoKB"),
        ("  copy_number: 2\n  genes: [TP53]\n  variant_classes: [Silent]\n", "copy-number rule"),
    ],
)
def test_a_rule_that_cannot_be_run_is_refused_with_the_reason(tmp_path, change, message):
    path = tmp_path / "rules.yaml"
    path.write_text("rules:\n- id: bad\n  name: A bad rule\n  value: 0\n" + change.replace("  value: 0\n", ""))

    with pytest.raises(ValueError, match=message):
        load_rules(path)


@pytest.mark.parametrize(
    ("text", "message"),
    [
        ("rules:\n- id: a\n  name: A\n", "'a'.*no value"),
        ("rules:\n- id: a\n  name: A\n  value: 0\n- id: a\n  name: B\n  value: 1\n", "'a' appears twice"),
        ("rules: [1]\n", "must be a mapping"),
        ("rulez: []\n", "rulez"),
        ("- just a list\n", "must hold a 'rules' list"),
    ],
)
def test_a_malformed_file_is_refused_with_the_reason(tmp_path, text, message):
    path = tmp_path / "rules.yaml"
    path.write_text(text)

    with pytest.raises(ValueError, match=message):
        load_rules(path)


def test_accepting_an_unknown_rule_is_refused(tmp_path):
    path = tmp_path / "rules.yaml"
    save_rules(path, [LOSS_IN_SUPPRESSORS])

    with pytest.raises(ValueError, match="no rule 'nope'"):
        accept_rules(path, ["nope"])


def test_every_rule_is_written_the_same_way_whatever_its_fields(tmp_path):
    path = tmp_path / "rules.yaml"
    save_rules(path, ready_made_rules())

    assert "{" not in path.read_text()  # even a rule with only simple fields is a block, not a one-liner


def test_protein_changes_are_kept_and_part_of_what_a_rule_does(tmp_path):
    path = tmp_path / "rules.yaml"
    rule = replace(LOSS_IN_SUPPRESSORS, id="braf", genes=("BRAF",), variant_classes=(), protein_changes=("V600E",))
    save_rules(path, [rule])
    accept_rules(path, ["braf"])
    assert by_id(load_rules(path))["braf"] == rule

    path.write_text(path.read_text().replace("V600E", "V600K"))

    assert by_id(load_rules(path))["braf"].status == "pending"  # a different change is a different rule


def test_a_copy_number_rule_cannot_name_protein_changes(tmp_path):
    path = tmp_path / "rules.yaml"
    path.write_text(
        "rules:\n- id: bad\n  name: Bad\n  value: 1\n  copy_number: 2\n  protein_changes: [V600E]\n"
    )

    with pytest.raises(ValueError, match="copy-number rule"):
        load_rules(path)
