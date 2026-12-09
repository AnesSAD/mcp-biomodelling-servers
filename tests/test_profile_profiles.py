"""Profile tables (spec 02): parsing, validation and gene-to-node aggregation."""
import math

import pytest

from PROFILE.services.model import load_model
from PROFILE.services.profiles import (
    MAX_COLUMNS,
    MAX_PATIENTS,
    build_profile,
    ignored_reason,
    parse_mapping,
    parse_table,
    patient_intersection,
    read_table,
)
from tests.test_profile_model import BND, CFG

# Mini model: A input; K constant; X <- A, !B; B <- A,X (dual); Out <- X; Z <- B (no $u_/$d_).


@pytest.fixture
def model(tmp_path):
    (tmp_path / "m.bnd").write_text(BND)
    (tmp_path / "m.cfg").write_text(CFG)
    return load_model(tmp_path / "m.bnd", tmp_path / "m.cfg")


def table(text: str, kind: str = "init_cond"):
    return parse_table(text.strip().splitlines(keepends=True), kind)


def profile(text: str, kind: str, model, mapping=None, name: str = "p"):
    return build_profile(name, kind, table(text, kind), model, mapping)


# -- reading -----------------------------------------------------------------


def test_reads_an_r_write_csv_with_na_tokens():
    raw = table('"","A","X","B"\n"P1",0.5,NA,\n"P2",NaN,1,0\n')
    assert raw.patients == ["P1", "P2"] and raw.columns == ["A", "X", "B"]
    assert raw.values[0, 0] == 0.5
    assert math.isnan(raw.values[0, 1]) and math.isnan(raw.values[0, 2]) and math.isnan(raw.values[1, 0])
    assert raw.values[1].tolist()[1:] == [1.0, 0.0]


def test_the_first_header_cell_can_be_anything_and_blank_lines_are_skipped():
    assert table("Patient,A\n\nP1,1\n\n").patients == ["P1"]
    assert table(",A\nP1,1").columns == ["A"]


def test_read_table_accepts_a_bom(tmp_path):
    path = tmp_path / "p.csv"
    path.write_bytes("﻿,A\nP1,0.5\n".encode())
    assert read_table(path, "init_cond").columns == ["A"]


def test_read_table_rejects_non_utf8(tmp_path):
    path = tmp_path / "p.csv"
    path.write_bytes(b",A\nP\xe9,1\n")
    with pytest.raises(ValueError, match="not UTF-8"):
        read_table(path, "init_cond")


@pytest.mark.parametrize(
    ("text", "kind", "message"),
    [
        (",A\nP1,1.2\n", "init_cond", r"1 invalid value.*line 2, patient 'P1', column 'A': '1.2' must be between 0 and 1"),
        (",A\nP1,-0.1\n", "rates_basic", "must be between 0 and 1"),
        (",A\nP1,0.5\n", "mutants", "must be 0, 1 or NA for this kind"),
        (",A\nP1,high\n", "init_cond", "is not a number"),
        (",A\nP1,inf\n", "init_cond", "not a finite number"),
    ],
)
def test_invalid_values_are_errors_never_clipped(text, kind, message):
    with pytest.raises(ValueError, match=message):
        table(text, kind)


def test_every_invalid_value_is_counted_but_only_a_few_are_shown():
    rows = "".join(f"P{i},2\n" for i in range(20))
    with pytest.raises(ValueError, match=r"20 invalid value.*\…") as exc:
        table(",A\n" + rows)
    assert exc.value.args[0].count("patient 'P") == 5


@pytest.mark.parametrize(
    ("text", "message"),
    [
        ("", "is empty"),
        (",A\n", "no patient rows"),
        ("A\nP1\n", "at least one data column"),
        ("id\tA\nP1\t1\n", "tab- or semicolon-separated"),
        ("id;A\nP1;1\n", "tab- or semicolon-separated"),
        (",A,\nP1,1,0\n", "needs a name"),
        (",A,A\nP1,1,0\n", r"Duplicate column.*'A'"),
        (",A\nP1,1\nP1,0\n", r"Duplicate patient ID.*'P1'"),
        (",A,B\nP1,1\n", "Line 2 has 2 fields; the header has 3"),
        (",A\n,1\n", "Line 2 has an empty patient ID"),
    ],
)
def test_structural_errors_are_actionable(text, message):
    with pytest.raises(ValueError, match=message):
        table(text)


def test_size_limits():
    rows = "".join(f"P{i},0.5\n" for i in range(MAX_PATIENTS))
    assert len(table(",A\n" + rows).patients) == MAX_PATIENTS
    with pytest.raises(ValueError, match=f"more than {MAX_PATIENTS} patients"):
        table(",A\n" + rows + "extra,0.5\n")
    names = [f"G{i}" for i in range(MAX_COLUMNS)]
    assert len(table("," + ",".join(names) + "\nP," + ",".join("0" * MAX_COLUMNS) + "\n").columns) == MAX_COLUMNS
    with pytest.raises(ValueError, match=f"{MAX_COLUMNS + 1} columns; the limit"):
        table("," + ",".join([*names, "extra"]) + "\n")


# -- node-level profiles -----------------------------------------------------


def test_unknown_columns_are_dropped_with_suggestions(model):
    p = profile(",X,x,Outt,Nope,A\nP1,1,0,1,1,0.5\n", "init_cond", model)
    assert p.nodes == ["A", "X"]  # model order, known columns only
    assert p.unknown_columns == {"x": ["X"], "Outt": ["Out"], "Nope": []}
    assert p.source_column_count == 5 and p.aggregation == "none"
    assert any("3 column(s) did not match" in w for w in p.warnings)


def test_a_profile_with_no_matching_column_is_an_error_with_suggestions(model):
    with pytest.raises(ValueError, match=r"None of the 2 columns match a node.*'x' → \['X'\].*case-sensitive"):
        profile(",x,a\nP1,1,0\n", "init_cond", model)


@pytest.mark.parametrize(
    ("kind", "ignored"),
    [
        ("init_cond", {}),
        ("rates_basic", {"Z": "no $u_/$d_"}),
        ("mutants", {"Z": "no $u_/$d_"}),
        # Z, Out and K regulate nothing rated; A is an input; X and B regulate rated nodes.
        ("rates_advanced", {"Z": "regulates no node", "Out": "regulates no node", "K": "regulates no node"}),
    ],
)
def test_columns_without_an_effect_for_the_kind_are_reported(model, kind, ignored):
    values = "0" if kind == "mutants" else "0.5"
    p = profile(f",A,K,X,B,Out,Z\nP1,{','.join([values] * 6)}\n", kind, model)
    assert set(p.ignored_columns) == set(ignored)
    for node, fragment in ignored.items():
        assert fragment in p.ignored_columns[node]
    assert ignored_reason("init_cond", "Z", model) is None


def test_coverage_counts_only_values_that_change_the_model(model):
    p = profile(",X,Z\nP1,1,1\nP2,NA,1\nP3,NA,NA\n", "mutants", model)
    assert p.coverage.to_dict() == {"P1": 1, "P2": 0, "P3": 0}  # Z has no rate parameters
    assert p.zero_coverage_patients == ["P2", "P3"]
    assert any("2 patient(s) have no usable value" in w for w in p.warnings)
    init = profile(",X,Z\nP1,1,1\nP2,NA,1\nP3,NA,NA\n", "init_cond", model)
    assert init.coverage.to_dict() == {"P1": 2, "P2": 1, "P3": 0}


def test_hash_identifies_kind_and_values_not_the_file_layout(model):
    base = profile(",A,X\nP1,0.5,1\nP2,0.2,0\n", "init_cond", model)
    assert len(base.content_hash) == 64
    assert profile(",X,A\nP1,1,0.5\nP2,0,0.2\n", "init_cond", model).content_hash == base.content_hash
    assert profile(",A,X,Nope\nP1,0.5,1,1\nP2,0.2,0,0\n", "init_cond", model).content_hash == base.content_hash
    assert profile(",A,X\nP1,0.5,1\nP2,0.2,0\n", "rates_basic", model).content_hash != base.content_hash
    assert profile(",A,X\nP1,0.5,1\nP2,0.3,0\n", "init_cond", model).content_hash != base.content_hash
    assert profile(",A,X\nP2,0.2,0\nP1,0.5,1\n", "init_cond", model).content_hash != base.content_hash  # patient order
    assert profile(",A,X\nP1,0.5,NA\nP2,0.2,0\n", "init_cond", model).content_hash != base.content_hash


# -- gene mapping ------------------------------------------------------------

MAPPING = "Node\tHGNC.symbols\nX\tG1, G2 ,G3\nB\tG4\nOut\tGOUT\nZ\t\nGhost\tG9\n"


def test_parse_mapping_follows_the_original_format():
    mapping = parse_mapping(MAPPING)
    assert mapping.genes_by_node == {
        "X": ("G1", "G2", "G3"), "B": ("G4",), "Out": ("GOUT",), "Z": (), "Ghost": ("G9",),
    }
    assert parse_mapping("X\tG1\nX\tG1,G2\n").genes_by_node == {"X": ("G1", "G2")}  # no header, merged
    assert parse_mapping("Node\tG\r\nX\tG1\r\n").genes_by_node == {"X": ("G1",)}


@pytest.mark.parametrize(
    ("text", "message"),
    [("", "no node rows"), ("Node\tHGNC.symbols\n", "no node rows"),
     ("X G1,G2\n", "no tab"), ("X\tG1\tG2\n", "expected 2")],
)
def test_parse_mapping_errors(text, message):
    with pytest.raises(ValueError, match=message):
        parse_mapping(text)


GENES = ",G1,G2,G3,G4,GOUT,g1\n"


def test_continuous_profiles_average_the_genes_of_a_node(model):
    p = profile(GENES + "P1,0,1,0.5,0.2,1,1\nP2,NA,NA,NA,NA,0,1\nP3,0.3,NA,NA,NA,0.1,0\n",
                "init_cond", model, parse_mapping(MAPPING))
    assert p.aggregation == "mean" and p.nodes == ["X", "B", "Out"]
    assert p.frame.loc["P1", "X"] == pytest.approx(0.5) and p.frame.loc["P1", "B"] == pytest.approx(0.2)
    assert math.isnan(p.frame.loc["P2", "X"])  # all genes missing
    assert p.frame.loc["P3", "X"] == pytest.approx(0.3)  # missing genes are skipped, not counted as 0


def test_binary_profiles_keep_a_node_only_when_its_genes_agree(model):
    p = profile(GENES + "P1,1,1,1,0,1,0\nP2,1,0,1,1,0,0\nP3,1,NA,1,NA,NA,0\nP4,0,0,0,1,1,0\nP5,NA,NA,NA,NA,NA,0\n",
                "mutants", model, parse_mapping(MAPPING))
    assert p.aggregation == "agreement"
    x = p.frame["X"].tolist()
    assert x[0] == 1 and math.isnan(x[1]) and x[2] == 1 and x[3] == 0 and math.isnan(x[4])
    assert p.frame["B"].tolist()[:2] == [0, 1]


def test_mapping_report_and_warnings(model):
    p = profile(",G1,G2,G4,g1,Q\nP1,1,1,0,1,1\n", "init_cond", model, parse_mapping(MAPPING))
    report = p.mapping
    assert report.mapped_nodes == 5
    assert report.nodes_not_in_model == ["Ghost"]
    assert report.nodes_without_profile_genes == ["Out", "Z"]  # no gene of these is a CSV column
    assert report.nodes_with_missing_genes == ["X"]  # G3 is not a column
    assert p.unknown_columns["g1"] == ["G1"] and p.unknown_columns["Q"] == []
    text = " ".join(p.warnings)
    assert "not in the model" in text and "only some of their mapped genes" in text


def test_node_names_given_with_a_mapping_are_called_out(model):
    p = profile(",G1,X\nP1,1,1\n", "init_cond", model, parse_mapping(MAPPING))
    assert p.nodes == ["X"] and "load it without a mapping" in " ".join(p.warnings)


def test_a_mapping_that_matches_no_column_is_an_error(model):
    with pytest.raises(ValueError, match=r"None of the 1 columns match a gene of the mapping.*'g1' → \['G1'\]"):
        profile(",g1\nP1,1\n", "init_cond", model, parse_mapping(MAPPING))


# -- several profiles --------------------------------------------------------


def test_patient_intersection_reports_who_is_left_out(model):
    a = profile(",A\nP1,1\nP2,1\nP3,1\n", "init_cond", model, name="a")
    b = profile(",X\nP3,1\nP1,1\nP4,1\n", "init_cond", model, name="b")
    common, excluded = patient_intersection([a, b])
    assert common == ["P1", "P3"]  # first profile's order
    assert excluded == {"a": ["P2"], "b": ["P4"]}
    assert patient_intersection([a]) == (["P1", "P2", "P3"], {"a": []})
    assert patient_intersection([]) == ([], {})
