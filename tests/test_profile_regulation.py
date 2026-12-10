"""Regulators derived from node logic, and the original reggraph format (spec 01)."""
import pytest

from PROFILE.services.regulation import (
    LogicSyntaxError,
    graph_from_logic,
    graph_from_reggraph,
    parse_logic,
    regulation_of,
    regulator_signs,
)


def roles(logic: str, node: str = "X"):
    regulation = regulation_of(node, logic)
    return regulation.activators, regulation.inhibitors, regulation.dual


@pytest.mark.parametrize(
    ("logic", "expected"),
    [
        ("(A & !B) | C", (("A", "C"), ("B",), ())),
        ("!(A | !B)", (("B",), ("A",), ())),
        ("!!A", (("A",), (), ())),
        ("A ^ B", ((), (), ("A", "B"))),
        ("(A&!B)|(!A&B)", ((), (), ("A", "B"))),
    ],
)
def test_roles_follow_the_truth_table(logic, expected):
    assert roles(logic) == expected


def test_redundant_truth_table_writing_does_not_create_dual_regulators():
    # Fumia-style: B occurs with both signs but never changes the result.
    assert roles("(A & !B) | (A & B)") == (("A",), (), ())


def test_variable_that_never_changes_the_result_is_not_a_regulator():
    assert roles("(!AKT) | (AKT)") == ((), (), ())
    assert roles("1") == ((), (), ())


def test_a_node_regulates_itself_when_its_own_value_matters():
    # As in the original .reggraph files, an input node activates itself.
    assert roles("(X)", node="X") == (("X",), (), ())
    assert roles("(A & !X) | B", node="X") == (("A", "B"), ("X",), ())
    assert roles("(A & X) | (A & !X)", node="X") == (("A",), (), ())


def test_operator_precedence_and_before_xor_before_or():
    # A | B ^ C & D parses as A | (B ^ (C & D))
    assert parse_logic("A | B ^ C & D") == (
        "or",
        [("var", "A"), ("xor", [("var", "B"), ("and", [("var", "C"), ("var", "D")])])],
    )


@pytest.mark.parametrize(
    ("words", "symbols"),
    [
        # NeKo writes capitals; MaBoSS accepts word operators in any case.
        ("((AKT1) AND NOT (PTEN))", "AKT1 & !PTEN"),
        ("((CREB1 OR CHEK1))", "CREB1 | CHEK1"),
        ("A xor B", "A ^ B"),
        ("not A And b", "!A & b"),
    ],
)
def test_word_operators_parse_like_symbols(words, symbols):
    assert parse_logic(words) == parse_logic(symbols)


def test_names_that_start_with_an_operator_word_stay_names():
    assert parse_logic("NOTCH1 & ORC1 | ANDR & XORX") == parse_logic(
        "(NOTCH1 & ORC1) | (ANDR & XORX)"
    )
    assert roles("NOT NOTCH1 OR ANDR") == (("ANDR",), ("NOTCH1",), ())


def test_large_logic_falls_back_to_occurrence_signs():
    logic = " & ".join(f"V{i}" for i in range(21)) + " & !V0"
    regulation = regulation_of("X", logic)
    assert regulation.method == "syntactic"
    assert regulation.dual == ("V0",)  # both signs occur, whatever the function
    assert regulator_signs("A & !B") == {"A": {"+"}, "B": {"-"}}


@pytest.mark.parametrize("logic", ["A & (B", "A &", "A $ B", "A B", ")"])
def test_unsupported_logic_is_reported_not_guessed(logic):
    with pytest.raises(LogicSyntaxError):
        parse_logic(logic)
    graph = graph_from_logic({"X": logic, "Y": "A"})
    assert "X" in graph.unparsed and "Y" in graph.by_node


def test_dead_ends_are_nodes_nothing_depends_on():
    graph = graph_from_logic({"A": "(A)", "B": "A", "C": "A & !B", "D": "C"})
    assert graph.dead_ends(["B", "C", "D"]) == ["D"]


REGGRAPH = """# comment
A -> B
A -| C
B -> C
B -| C
A -> A
"""


def test_reggraph_uses_target_action_player_and_detects_dual():
    graph = graph_from_reggraph(REGGRAPH, ["A", "B", "C"])
    assert graph.source == "reggraph"
    assert graph.by_node["A"].inhibitors == ("C",)
    assert graph.by_node["B"].dual == ("C",)
    assert graph.by_node["C"].regulators == ()
    assert graph.by_node["A"].activators == ("A", "B")  # "A -> A" is kept
    assert graph.dead_ends(["A", "B", "C"]) == ["A"]  # regulating only itself is still a dead end


@pytest.mark.parametrize(
    ("text", "message"),
    [("A -> Z", "unknown node 'Z'"), ("A => B", "expected"), ("A -> B C", "expected")],
)
def test_reggraph_errors_name_the_line(text, message):
    with pytest.raises(ValueError, match=message):
        graph_from_reggraph(text, ["A", "B"])
