"""Interpretation rules turn raw variants into calls (spec 12, M1).

The seam is ``interpret``: raw files and rules in, a profile and the reasons
behind each call out. Expected values come from ``build_mutant_profile``, the
validated port of the original, and (in later slices) from the original's own
R output in ``tests/data/profile/omics``.
"""
from dataclasses import replace
from pathlib import Path

import pandas as pd
import pytest

from PROFILE.services.interpret import interpret
from PROFILE.services.model import load_model
from PROFILE.services.omics import build_mutant_profile
from PROFILE.services.profiles import read_mapping
from PROFILE.services.rules import Rule, ready_made_rules

DATA = Path(__file__).parent / "data" / "profile"
OMICS = DATA / "omics"
MUTATIONS = {"mutations_path": OMICS / "mutations.txt", "sample_id_length": 15}


@pytest.fixture(scope="module")
def model():
    return load_model(DATA / "Fumia2013.bnd", DATA / "Fumia2013.cfg")


@pytest.fixture(scope="module")
def mapping():
    return read_mapping(OMICS / "mapping.txt")


def switched_on(*rule_ids):
    return [replace(rule, enabled=True) for rule in ready_made_rules() if rule.id in rule_ids]


def test_the_truncating_rule_alone_gives_the_profile_of_the_port_without_tables(model, mapping):
    expected = build_mutant_profile("p", model, mapping=mapping, **MUTATIONS).profile.frame

    result = interpret(model, mapping=mapping, rules=switched_on("truncating"), **MUTATIONS)

    pd.testing.assert_frame_equal(result.profile.frame, expected, check_names=False)


# ---------------------------------------------------------------------------
# Tier 1: OncoKB, exact protein changes
# ---------------------------------------------------------------------------

MAF_HEADER = "Hugo_Symbol\tTumor_Sample_Barcode\tVariant_Classification\tMA:protein.change\n"


def write_inputs(tmp_path, records, oncokb):
    maf = tmp_path / "mutations.txt"
    maf.write_text(MAF_HEADER + "".join("\t".join(r) + "\n" for r in records))
    table = tmp_path / "oncokb.txt"
    table.write_text("Gene\tAlteration\tMutation Effect\n" + "".join("\t".join(r) + "\n" for r in oncokb))
    return maf, table


def test_oncokb_overrides_the_truncating_rule_variant_by_variant(model, mapping, tmp_path):
    maf, table = write_inputs(
        tmp_path,
        [
            ("TP53", "P1", "Nonsense_Mutation", "R213*"),  # listed as a gain: Tier 1 wins, 1
            ("TP53", "P2", "Nonsense_Mutation", "R213*"),  # same variant ...
            ("TP53", "P2", "Frame_Shift_Del", "X1"),  # ... plus one OncoKB knows nothing about: 0 beats 1
        ],
        [("TP53", "R213*", "Gain-of-function")],
    )
    rules = switched_on("truncating")

    result = interpret(model, mapping=mapping, rules=rules, mutations_path=maf, oncokb_path=table)
    expected = build_mutant_profile(
        "p", model, mapping=mapping, mutations_path=maf, oncokb_path=table
    ).profile.frame

    pd.testing.assert_frame_equal(result.profile.frame, expected, check_names=False)
    assert result.profile.frame["p53"].to_dict() == {"P1": 1.0, "P2": 0.0}
    overridden = result.calls[(result.calls.rule_id == "truncating") & (result.calls.patient == "P1")]
    assert overridden["applied"].tolist() == [False]
    assert result.calls[result.calls.rule_id == "oncokb"]["tier"].eq(1).all()


def test_loss_in_oncokb_gives_0(model, mapping, tmp_path):
    maf, table = write_inputs(
        tmp_path,
        [("PTEN", "P1", "Missense_Mutation", "R130G")],
        [("PTEN", "R130G", "Loss-of-function")],
    )

    result = interpret(model, mapping=mapping, rules=[], mutations_path=maf, oncokb_path=table)

    assert result.profile.frame["PTEN"].to_dict() == {"P1": 0.0}


# ---------------------------------------------------------------------------
# Tier 2: the driver rules, and parity with the original's R output
# ---------------------------------------------------------------------------

ALL_READY_MADE = ("truncating", "driver_oncogene", "driver_suppressor")
TABLES = {"oncokb_path": OMICS / "oncokb.txt", "drivers_path": OMICS / "drivers.csv"}


def test_all_ready_made_rules_reproduce_the_originals_r_output(model, mapping):
    original = pd.read_csv(OMICS / "expected_mutations.csv", index_col=0)

    result = interpret(
        model, mapping=mapping, rules=switched_on(*ALL_READY_MADE), oncokb_matching="exact", **MUTATIONS, **TABLES
    )

    frame = result.profile.frame
    assert sorted(frame.index) == sorted(original.index)
    assert sorted(frame.columns) == sorted(original.columns)
    pd.testing.assert_frame_equal(
        frame.loc[original.index, original.columns], original.astype(float), check_names=False
    )


def write_driver_inputs(tmp_path, records, oncokb=()):
    maf = tmp_path / "mutations.txt"
    maf.write_text(
        "Hugo_Symbol\tTumor_Sample_Barcode\tVariant_Classification\tMA:protein.change\tSIFT\tPolyPhen\n"
        + "".join("\t".join(r) + "\n" for r in records)
    )
    table = tmp_path / "oncokb.txt"
    table.write_text("Gene\tAlteration\tMutation Effect\n" + "".join("\t".join(r) + "\n" for r in oncokb))
    drivers = tmp_path / "drivers.csv"
    drivers.write_text("Invented\ngene;oncogene q-value;tsg q-value\nTP53;0.9;0.0\nPIK3CA;0.0;0.9\n")
    return maf, table, drivers


def test_a_variant_listed_in_oncokb_is_not_open_to_the_driver_rules(model, mapping, tmp_path):
    maf, table, drivers = write_driver_inputs(
        tmp_path,
        [
            ("TP53", "P1", "Missense_Mutation", "R175H", "deleterious(0)", ""),  # listed, no Gain or Loss
            ("TP53", "P2", "Missense_Mutation", "R248Q", "deleterious(0)", ""),  # not listed: 0
        ],
        [("TP53", "R175H", "Unknown")],
    )

    result = interpret(
        model, mapping=mapping, rules=switched_on(*ALL_READY_MADE),
        mutations_path=maf, oncokb_path=table, drivers_path=drivers,
    )

    assert result.profile.frame["p53"].to_dict() == {"P1": pytest.approx(float("nan"), nan_ok=True), "P2": 0.0}


def test_a_rule_that_needs_the_driver_table_says_so_when_it_is_missing(model, mapping, tmp_path):
    maf, _, _ = write_driver_inputs(
        tmp_path, [("TP53", "P1", "Missense_Mutation", "R248Q", "deleterious(0)", "")]
    )

    result = interpret(model, mapping=mapping, rules=switched_on("driver_suppressor"), mutations_path=maf)

    assert result.calls.empty
    assert any("driver_suppressor" in w and "driver table" in w for w in result.warnings)


# ---------------------------------------------------------------------------
# Tier 1: general OncoKB entries (spec 12, RU-4)
# ---------------------------------------------------------------------------


def general_case(tmp_path, records, oncokb):
    maf, table = write_inputs(tmp_path, records, oncokb)
    return {"mutations_path": maf, "oncokb_path": table}


def test_a_general_truncating_entry_covers_truncating_variants_and_beats_tier_2(model, mapping, tmp_path):
    inputs = general_case(
        tmp_path,
        [("TP53", "P1", "Frame_Shift_Del", "X1"), ("TP53", "P2", "Missense_Mutation", "R1H")],
        [("TP53", "Truncating Mutations", "Gain-of-function")],  # contrived: differs from Tier 2's 0
    )

    result = interpret(model, mapping=mapping, rules=switched_on("truncating"), **inputs)

    assert result.profile.frame["p53"].to_dict() == {"P1": 1.0, "P2": pytest.approx(float("nan"), nan_ok=True)}
    assert result.calls[result.calls.tier == 1]["rule_id"].tolist() == ["oncokb_truncating"]


def test_a_general_oncogenic_entry_covers_any_variant_that_is_not_silent(model, mapping, tmp_path):
    inputs = general_case(
        tmp_path,
        [("PIK3CA", "P1", "Missense_Mutation", "E1A"), ("PIK3CA", "P2", "Silent", "E2E")],
        [("PIK3CA", "Oncogenic Mutations", "Gain-of-function")],
    )

    result = interpret(model, mapping=mapping, rules=[], **inputs)

    assert result.profile.frame["PI3K"].to_dict() == {"P1": 1.0, "P2": pytest.approx(float("nan"), nan_ok=True)}
    assert result.calls["rule_id"].tolist() == ["oncokb_oncogenic"]


def test_an_exact_entry_beats_a_general_one(model, mapping, tmp_path):
    inputs = general_case(
        tmp_path,
        [("PIK3CA", "P1", "Missense_Mutation", "E1A")],
        [("PIK3CA", "E1A", "Loss-of-function"), ("PIK3CA", "Oncogenic Mutations", "Gain-of-function")],
    )

    result = interpret(model, mapping=mapping, rules=[], **inputs)

    assert result.profile.frame["PI3K"].to_dict() == {"P1": 0.0}
    assert result.calls["rule_id"].tolist() == ["oncokb"]


def test_exact_mode_ignores_general_entries_as_the_original_does(model, mapping, tmp_path):
    inputs = general_case(
        tmp_path,
        [("PIK3CA", "P1", "Missense_Mutation", "E1A")],
        [("PIK3CA", "Oncogenic Mutations", "Gain-of-function")],
    )

    result = interpret(model, mapping=mapping, rules=[], oncokb_matching="exact", **inputs)

    assert result.calls.empty
    assert result.profile.frame["PI3K"].isna().all()


def test_a_variant_covered_by_a_general_entry_is_closed_to_the_driver_rules(model, mapping, tmp_path):
    maf, table, drivers = write_driver_inputs(
        tmp_path,
        [("TP53", "P1", "Missense_Mutation", "R175H", "deleterious(0)", "")],
        [("TP53", "Oncogenic Mutations", "Unknown")],  # covered, but no Gain or Loss
    )

    result = interpret(
        model, mapping=mapping, rules=switched_on(*ALL_READY_MADE),
        mutations_path=maf, oncokb_path=table, drivers_path=drivers,
    )

    assert result.profile.frame["p53"].isna().all()


def test_an_unknown_matching_mode_is_refused(model, mapping, tmp_path):
    inputs = general_case(tmp_path, [("TP53", "P1", "Missense_Mutation", "R1H")], [])

    with pytest.raises(ValueError, match="oncokb_matching"):
        interpret(model, mapping=mapping, rules=[], oncokb_matching="loose", **inputs)


# ---------------------------------------------------------------------------
# Copy number: GISTIC +2 and -2
# ---------------------------------------------------------------------------

CNA = {"cna_path": OMICS / "cna.txt", "symbols_path": OMICS / "symbols.txt"}
COPY_NUMBER_RULES = ("amplification", "deep_deletion")


def assert_equals_original(frame, name):
    original = pd.read_csv(OMICS / f"expected_{name}.csv", index_col=0)
    assert sorted(frame.index) == sorted(original.index)
    assert sorted(frame.columns) == sorted(original.columns)
    pd.testing.assert_frame_equal(
        frame.loc[original.index, original.columns], original.astype(float), check_names=False
    )


def test_the_copy_number_rules_reproduce_the_originals_r_output(model, mapping):
    result = interpret(model, mapping=mapping, rules=switched_on(*COPY_NUMBER_RULES), **CNA)

    assert_equals_original(result.profile.frame, "CNA")


def test_mutations_and_copy_number_together_reproduce_the_originals_r_output(model, mapping):
    result = interpret(
        model, mapping=mapping, rules=switched_on(*ALL_READY_MADE, *COPY_NUMBER_RULES),
        oncokb_matching="exact", **MUTATIONS, **CNA, **TABLES,
    )

    assert_equals_original(result.profile.frame, "mutCNA")


def write_cna(tmp_path, rows):
    path = tmp_path / "cna.txt"
    path.write_text("Hugo_Symbol\tP1\n" + "".join(f"{gene}\t{level}\n" for gene, level in rows))
    return path


def test_a_mutation_value_beats_copy_number_for_the_same_patient_and_gene(model, mapping, tmp_path):
    maf, table = write_inputs(tmp_path, [("TP53", "P1", "Frame_Shift_Del", "X1")], [])

    result = interpret(
        model, mapping=mapping, rules=switched_on("truncating", *COPY_NUMBER_RULES),
        mutations_path=maf, cna_path=write_cna(tmp_path, [("TP53", 2)]),
    )

    assert result.profile.frame["p53"].to_dict() == {"P1": 0.0}
    amplification = result.calls[result.calls.rule_id == "amplification"]
    assert amplification["applied"].tolist() == [False]


def test_an_oncokb_amplification_entry_is_tier_1_and_beats_the_tier_2_rule(model, mapping, tmp_path):
    _, table = write_inputs(tmp_path, [], [("TP53", "Amplification", "Loss-of-function")])  # contrived
    inputs = {"cna_path": write_cna(tmp_path, [("TP53", 2)]), "oncokb_path": table}

    result = interpret(model, mapping=mapping, rules=switched_on("amplification"), **inputs)

    assert result.profile.frame["p53"].to_dict() == {"P1": 0.0}
    by_rule = result.calls.set_index("rule_id")
    assert by_rule.loc["oncokb_amplification", ["tier", "applied"]].tolist() == [1, True]
    assert by_rule.loc["amplification", "applied"] == False  # noqa: E712

    exact = interpret(model, mapping=mapping, rules=switched_on("amplification"), oncokb_matching="exact", **inputs)
    assert exact.profile.frame["p53"].to_dict() == {"P1": 1.0}


def test_a_deletion_entry_applies_only_to_a_deep_deletion(model, mapping, tmp_path):
    _, table = write_inputs(tmp_path, [], [("TP53", "Deletion", "Loss-of-function")])

    result = interpret(
        model, mapping=mapping, rules=[],
        cna_path=write_cna(tmp_path, [("TP53", 2)]), oncokb_path=table,
    )

    assert result.calls.empty


def test_files_with_no_patient_in_common_are_explained(model, mapping, tmp_path):
    maf, _ = write_inputs(tmp_path, [("TP53", "P9", "Frame_Shift_Del", "X1")], [])

    with pytest.raises(ValueError, match="No patient is in both files"):
        interpret(model, mapping=mapping, rules=[], mutations_path=maf, cna_path=write_cna(tmp_path, [("TP53", 2)]))


def test_some_input_file_is_needed(model, mapping):
    with pytest.raises(ValueError, match="mutations_path, cna_path"):
        interpret(model, mapping=mapping, rules=[])


def test_an_empty_oncokb_table_is_not_an_error(model, mapping, tmp_path):
    maf, table = write_inputs(tmp_path, [("PTEN", "P1", "Missense_Mutation", "R130G")], [])  # header only
    cna = write_cna(tmp_path, [("TP53", 2)])

    result = interpret(model, mapping=mapping, rules=[], mutations_path=maf, cna_path=cna, oncokb_path=table)

    assert result.calls.empty
    assert result.profile.frame.isna().all().all()


# ---------------------------------------------------------------------------
# Rules on an exact protein change
# ---------------------------------------------------------------------------


def braf_v600e(**changes):
    return Rule(
        id="braf_v600e", name="BRAF V600E is an activation", value=1, genes=("BRAF",),
        protein_changes=("V600E",), enabled=True, **changes,
    )


def test_a_rule_can_name_an_exact_protein_change(model, mapping, tmp_path):
    maf, _ = write_inputs(
        tmp_path,
        [
            ("BRAF", "P1", "Missense_Mutation", "V600E"),
            ("BRAF", "P2", "Missense_Mutation", "V600K"),  # another change in the same gene
            ("RAF1", "P3", "Missense_Mutation", "V600E"),  # the same change in another gene
        ],
        [],
    )

    result = interpret(model, mapping=mapping, rules=[braf_v600e()], mutations_path=maf)

    assert result.profile.frame["Raf"].dropna().to_dict() == {"P1": 1.0}
    assert result.calls["patient"].tolist() == ["P1"]


def test_the_p_prefix_of_hgvs_changes_does_not_matter(model, mapping, tmp_path):
    maf = tmp_path / "mutations.txt"
    maf.write_text(
        "Hugo_Symbol\tTumor_Sample_Barcode\tVariant_Classification\tHGVSp_Short\n"
        "BRAF\tP1\tMissense_Mutation\tp.V600E\n"
    )
    rule = replace(braf_v600e(), protein_changes=("p.V600E",))  # written either way

    result = interpret(model, mapping=mapping, rules=[rule], mutations_path=maf)

    assert result.profile.frame["Raf"].to_dict() == {"P1": 1.0}


def test_every_filled_field_must_match_with_a_protein_change(model, mapping, tmp_path):
    maf, _ = write_inputs(tmp_path, [("BRAF", "P1", "Missense_Mutation", "V600E")], [])
    rule = replace(braf_v600e(), variant_classes=("Silent",))

    result = interpret(model, mapping=mapping, rules=[rule], mutations_path=maf)

    assert result.calls.empty


def test_a_protein_change_rule_says_so_when_the_file_has_no_such_column(model, mapping, tmp_path):
    maf = tmp_path / "mutations.txt"
    maf.write_text(
        "Hugo_Symbol\tTumor_Sample_Barcode\tVariant_Classification\nBRAF\tP1\tMissense_Mutation\n"
    )

    result = interpret(model, mapping=mapping, rules=[braf_v600e()], mutations_path=maf)

    assert result.calls.empty
    assert any("braf_v600e" in w and "protein change column" in w for w in result.warnings)
