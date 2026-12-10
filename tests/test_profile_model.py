"""Model loading and node classification (spec 01), on real pyMaBoSS objects."""
from pathlib import Path

import pytest

from PROFILE.services.model import load_model, node_kind

ROOT = Path(__file__).resolve().parent.parent
MONTAGUD = (ROOT / "models" / "Montagud2021_Prostate_Cancer.bnd", ROOT / "models" / "Montagud2021_Prostate_Cancer.cfg")

RATES = "@logic ? $u_{0} : 0"
RATES_DOWN = "@logic ? 0 : $d_{0}"


def node(name: str, logic: str, *, params: bool = True) -> str:
    up = RATES.format(name) if params else "@logic ? 1 : 0"
    down = RATES_DOWN.format(name) if params else "@logic ? 0 : 1"
    return f"Node {name} {{\n  logic = ({logic});\n  rate_up = {up};\n  rate_down = {down};\n}}\n"


# A: input, K: constant, X: A & !B, B: XOR-like (dual), Out: output, Z: no rate parameters.
BND = (
    node("A", "A") + node("K", "1") + node("X", "A & !B") + node("B", "(A & !X) | (!A & X)")
    + node("Out", "X") + node("Z", "B", params=False)
)
CFG = "\n".join(
    ["time_tick = 0.1;", "max_time = 5;", "sample_count = 100;", "thread_count = 1;"]
    + [f"$u_{n} = 1;\n$d_{n} = 1;" for n in ("A", "K", "X", "B", "Out")]
    + [f"{n}.is_internal = 1;" for n in ("A", "K", "X", "B", "Z")]
    + ["Out.is_internal = 0;", "[A].istate = 0.25[1], 0.75[0];"]
)


@pytest.fixture
def mini(tmp_path):
    (tmp_path / "m.bnd").write_text(BND)
    (tmp_path / "m.cfg").write_text(CFG)
    return load_model(tmp_path / "m.bnd", tmp_path / "m.cfg")


@pytest.mark.parametrize(
    ("name", "rule", "kind"),
    [("A", "(A)", "input"), ("A", " ( A ) ", "input"), ("K", "(1)", "constant"),
     ("K", "0", "constant"), ("X", "(A & !B)", "regulated"), ("X", "X | A", "regulated")],
)
def test_node_kind(name, rule, kind):
    assert node_kind(name, rule) == kind


def test_nodes_are_classified(mini):
    assert mini.names(kind="input") == ["A"]
    assert mini.names(kind="constant") == ["K"]
    assert mini.names(kind="regulated") == ["X", "B", "Out", "Z"]
    assert mini.declared_outputs == ["Out"]


def test_rate_parameters_are_detected_per_node(mini):
    assert mini.without_rate_parameters == ["Z"]
    assert mini.nodes["X"].has_rate_parameters


def test_regulators_and_dual_nodes(mini):
    assert mini.nodes["X"].regulation.activators == ("A",)
    assert mini.nodes["X"].regulation.inhibitors == ("B",)
    assert mini.nodes["B"].regulation.dual == ("A", "X")
    assert mini.dual_regulations == {"B": ["A", "X"]}


def test_suggested_outputs_exclude_inputs_and_constants(mini):
    assert mini.dead_ends == ["Out", "Z"]


def test_initial_state_and_settings_are_read_from_the_cfg(mini):
    assert mini.nodes["A"].initial_probability_on == pytest.approx(0.25)
    assert {k: mini.settings[k] for k in ("max_time", "sample_count", "time_tick", "thread_count")} == {
        "max_time": 5.0, "sample_count": 100.0, "time_tick": 0.1, "thread_count": 1.0}


def test_revision_is_stable_and_changes_with_the_model(tmp_path, mini):
    (tmp_path / "again.bnd").write_text(BND)
    (tmp_path / "again.cfg").write_text(CFG)
    assert load_model(tmp_path / "again.bnd", tmp_path / "again.cfg").revision == mini.revision
    (tmp_path / "other.cfg").write_text(CFG.replace("sample_count = 100", "sample_count = 200"))
    assert load_model(tmp_path / "again.bnd", tmp_path / "other.cfg").revision != mini.revision


def test_reggraph_replaces_the_derived_graph(tmp_path):
    (tmp_path / "m.bnd").write_text(BND)
    (tmp_path / "m.cfg").write_text(CFG)
    model = load_model(tmp_path / "m.bnd", tmp_path / "m.cfg", reggraph_text="B -> A\nB -| X\n")
    assert model.graph.source == "reggraph"
    assert model.nodes["B"].regulation.activators == ("A",)
    assert model.nodes["B"].regulation.method == "reggraph"
    assert model.dual_regulations == {}


def test_word_operator_logic_from_neko_gets_regulators(tmp_path):
    # NeKo exports AND/OR/NOT; every rule must parse and yield its regulators.
    bnd = node("P", "P") + node("A", "(P) AND NOT (T)") + node("T", "(A OR P)")
    cfg = "sample_count = 10;\n" + "\n".join(f"$u_{n} = 1;\n$d_{n} = 1;" for n in "PAT")
    (tmp_path / "w.bnd").write_text(bnd)
    (tmp_path / "w.cfg").write_text(cfg)
    model = load_model(tmp_path / "w.bnd", tmp_path / "w.cfg")
    assert all(n.regulation is not None for n in model.nodes.values())
    assert model.nodes["A"].regulation.activators == ("P",)
    assert model.nodes["A"].regulation.inhibitors == ("T",)
    assert model.nodes["T"].regulation.activators == ("A", "P")


def test_malformed_model_is_reported(tmp_path):
    (tmp_path / "bad.bnd").write_text("Node A { logic = (A & ; }")
    (tmp_path / "bad.cfg").write_text("sample_count = 10;")
    with pytest.raises(RuntimeError, match="Error loading MaBoSS model"):
        load_model(tmp_path / "bad.bnd", tmp_path / "bad.cfg")


def test_montagud_model_matches_the_known_simulation_setup():
    model = load_model(*MONTAGUD)
    assert len(model.nodes) == 133
    assert model.declared_outputs == ["Apoptosis", "Metastasis", "Proliferation"]
    assert len(model.names(kind="input")) == 11
    assert model.without_rate_parameters == []
    assert set(model.declared_outputs) <= set(model.dead_ends)
    assert model.nodes["AR"].regulation.inhibitors == ("MDM2", "NCOR1", "NCOR2", "PTEN")
