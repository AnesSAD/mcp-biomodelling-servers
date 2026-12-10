"""Personalization methods (spec 03), including a check against the original algorithm."""
import re
from pathlib import Path

import numpy as np
import pytest

from PROFILE.services.model import load_model
from PROFILE.services.personalize import (
    apply_changes,
    personalize,
    validate_rate_factor,
)
from PROFILE.services.profiles import build_profile, parse_table
from tests.test_profile_model import BND, CFG
from tests.test_profile_model import node as node_text

ROOT = Path(__file__).resolve().parent.parent
# Mini model: A input (istate 0.25); K constant 1; X <- A, !B; B <- A,X (dual); Out <- X; Z <- B
# and Z has no $u_/$d_ parameters.


def load(tmp_path, bnd=BND, cfg=CFG):
    (tmp_path / "m.bnd").write_text(bnd)
    (tmp_path / "m.cfg").write_text(cfg)
    return load_model(tmp_path / "m.bnd", tmp_path / "m.cfg")


@pytest.fixture
def model(tmp_path):
    return load(tmp_path)


def prof(model, kind, text, name=None):
    return build_profile(name or kind, kind, parse_table(text.strip().splitlines(keepends=True), kind), model)


def changes(result, **match):
    return [
        c for c in result.changes
        if all(getattr(c, key) == value for key, value in match.items())
    ]


def one(result, node, parameter, method):
    (change,) = changes(result, node=node, parameter=parameter, method=method)
    return change


# -- init_cond ---------------------------------------------------------------


def test_init_cond_sets_the_initial_probability_rounded_to_5_decimals(model):
    result = personalize(model, "P1", [prof(model, "init_cond", ",A,X,Z\nP1,0.123456,NA,1\n")])
    a = one(result, "A", "istate", "init_cond")
    assert (a.before, a.after) == (0.25, 0.12346)
    assert one(result, "Z", "istate", "init_cond").after == 1  # applies to nodes without rate parameters
    assert not changes(result, node="X")  # NA is skipped
    assert result.skipped == []


# -- rates_basic -------------------------------------------------------------


def test_rates_basic_scales_up_and_down_rates_and_sets_the_initial_state(model):
    result = personalize(model, "P1", [prof(model, "rates_basic", ",X,Out\nP1,1,0.5\n")], rate_factor=100)
    assert (one(result, "X", "$u_X", "rates_basic").after, one(result, "X", "$d_X", "rates_basic").after) == (100.0, 0.01)
    assert one(result, "X", "istate", "rates_basic").after == 1.0
    # v = 0.5 leaves the rates unchanged
    assert one(result, "Out", "$u_Out", "rates_basic").after == 1.0 == one(result, "Out", "$d_Out", "rates_basic").after
    assert one(result, "Out", "istate", "rates_basic").after == 0.5


def test_rates_basic_down_factor_is_the_rounded_inverse_of_the_rounded_up_factor(model):
    # The original rounds 1/round(f^(2v-1), 5), which is not round(f^(1-2v), 5).
    result = personalize(model, "P1", [prof(model, "rates_basic", ",X\nP1,0.3\n")], rate_factor=100)
    up = round(100 ** (2 * 0.3 - 1), 5)
    assert one(result, "X", "$u_X", "rates_basic").after == up * 1.0 == 0.15849
    assert one(result, "X", "$d_X", "rates_basic").after == round(1 / up, 5) == 6.30955  # not 6.30957


def test_rates_basic_multiplies_the_cfg_value_not_one(tmp_path):
    cfg = CFG.replace("$u_X = 1;", "$u_X = 2.5;")
    result = personalize(
        load(tmp_path, cfg=cfg), "P1",
        [prof(load(tmp_path, cfg=cfg), "rates_basic", ",X\nP1,1\n")], rate_factor=10,
    )
    assert one(result, "X", "$u_X", "rates_basic").before == 2.5
    assert one(result, "X", "$u_X", "rates_basic").after == 25.0


def test_nodes_without_rate_parameters_are_skipped_and_reported(model):
    for kind, values in (("rates_basic", "0.9"), ("mutants", "1")):
        result = personalize(model, "P1", [prof(model, kind, f",Z\nP1,{values}\n")], rate_factor=100)
        assert result.changes == []
        assert [(s.node, s.method) for s in result.skipped] == [("Z", kind)]
        assert "no $u_/$d_" in result.skipped[0].reason


# -- rates_advanced ----------------------------------------------------------


def test_rates_advanced_scales_a_node_by_the_mean_of_its_regulators(model):
    csv = ",A,X,B\nP1,0.8,0.4,0.2\n"
    result = personalize(model, "P1", [prof(model, "rates_advanced", csv)], rate_factor=100)
    f = lambda v: round(100 ** (2 * v - 1), 5)  # noqa: E731
    assert one(result, "X", "$u_X", "rates_advanced").after == f(0.8)  # activator A
    assert one(result, "X", "$d_X", "rates_advanced").after == f(0.2)  # inhibitor B: scales $d directly
    assert one(result, "Out", "$u_Out", "rates_advanced").after == f(0.4)  # activator X
    assert not changes(result, node="Out", parameter="$d_Out")  # no inhibitor
    assert one(result, "A", "$u_A", "rates_advanced").after == f(0.8)  # the input regulates itself
    assert one(result, "A", "istate", "rates_advanced").after == 0.8  # input nodes get their value


def test_rates_advanced_counts_dual_regulators_as_both_and_says_so(model):
    result = personalize(model, "P1", [prof(model, "rates_advanced", ",A,X\nP1,0.8,0.4\n")], rate_factor=100)
    expected = round(100 ** (2 * 0.6 - 1), 5)  # mean of the two dual regulators
    up, down = one(result, "B", "$u_B", "rates_advanced"), one(result, "B", "$d_B", "rates_advanced")
    assert up.after == down.after == expected
    assert "dual regulator(s) counted as both" in up.note and "A, X" in up.note
    assert any("dual" in note and "A, X" in note for note in result.notes)


def test_rates_advanced_skips_missing_regulator_values_and_unrated_targets(model):
    # Z is regulated by B but has no rate parameters; X's regulator A is NA, so only B counts.
    result = personalize(model, "P1", [prof(model, "rates_advanced", ",A,B\nP1,NA,0.2\n")], rate_factor=100)
    assert one(result, "X", "$d_X", "rates_advanced").after == round(100 ** (2 * 0.2 - 1), 5)
    assert not changes(result, node="X", parameter="$u_X")
    assert [(s.node, s.method) for s in result.skipped] == [("Z", "rates_advanced")]
    assert not changes(result, node="A")  # input value is NA


# -- mutants -----------------------------------------------------------------


def test_mutants_lock_nodes_off_or_on(model):
    result = personalize(model, "P1", [prof(model, "mutants", ",X,Out,B\nP1,0,1,NA\n")])
    assert [(c.parameter, c.after) for c in changes(result, node="X")] == [("$u_X", 0.0), ("istate", 0.0)]
    assert [(c.parameter, c.after) for c in changes(result, node="Out")] == [("$d_Out", 0.0), ("istate", 1.0)]
    assert not changes(result, node="B")


# -- combination, order, preparation ----------------------------------------


def test_methods_run_in_the_original_order_and_each_reads_the_current_value(model):
    profiles = [  # given in a scrambled order on purpose
        prof(model, "mutants", ",X\nP1,1\n"),
        prof(model, "rates_advanced", ",A\nP1,1\n"),
        prof(model, "rates_basic", ",X\nP1,1\n"),
        prof(model, "init_cond", ",X\nP1,0.2\n"),
    ]
    result = personalize(model, "P1", profiles, rate_factor=10)
    assert [c.method for c in result.changes if c.node == "X"] == [
        "init_cond", "rates_basic", "rates_basic", "rates_basic", "rates_advanced", "mutants", "mutants"]
    istates = changes(result, node="X", parameter="istate")
    assert [(c.method, c.before, c.after) for c in istates] == [
        ("init_cond", 0.5, 0.2), ("rates_basic", 0.2, 1.0), ("mutants", 1.0, 1.0)]
    # rates_advanced multiplies what rates_basic left in $u_X; a mutant overrides everything last.
    assert one(result, "X", "$u_X", "rates_basic").after == 10.0
    assert one(result, "X", "$u_X", "rates_advanced").before == 10.0
    assert one(result, "X", "$u_X", "rates_advanced").after == 100.0
    assert one(result, "X", "$d_X", "mutants").after == 0.0


def test_cfg_initial_states_are_kept_unless_reset_inputs_to_is_given(model):
    assert personalize(model, "P1", [prof(model, "init_cond", ",X\nP1,1\n")]).changes[0].node == "X"
    result = personalize(model, "P1", [prof(model, "init_cond", ",A\nP1,0.9\n")], reset_inputs_to=0.5)
    prepared = changes(result, method="reset_inputs")
    assert [(c.node, c.before, c.after) for c in prepared] == [("A", 0.25, 0.5), ("K", 0.5, 1.0)]  # input, constant
    assert (one(result, "A", "istate", "init_cond").before, one(result, "A", "istate", "init_cond").after) == (0.5, 0.9)


def test_rate_factor_rules(model):
    profile = prof(model, "rates_basic", ",X\nP1,1\n")
    with pytest.raises(ValueError, match="rate_factor is required"):
        personalize(model, "P1", [profile])
    for bad in (1, 0.5, float("nan")):
        with pytest.raises(ValueError, match="greater than 1"):
            personalize(model, "P1", [profile], rate_factor=bad)
    with pytest.raises(ValueError, match="too large"):
        personalize(model, "P1", [profile], rate_factor=1e6)
    assert validate_rate_factor(200000) == 200000
    unused = personalize(model, "P1", [prof(model, "init_cond", ",X\nP1,1\n")], rate_factor=100)
    assert "rate_factor was given but" in unused.notes[0]


def test_input_errors(model):
    init = prof(model, "init_cond", ",X\nP1,1\n")
    with pytest.raises(ValueError, match="at most one profile per kind"):
        personalize(model, "P1", [init, prof(model, "init_cond", ",X\nP1,0\n", name="other")])
    with pytest.raises(ValueError, match=r"Patient 'P9' is not in profile 'init_cond'"):
        personalize(model, "P9", [init])
    with pytest.raises(ValueError, match="between 0 and 1"):
        personalize(model, "P1", [init], reset_inputs_to=2)


# -- nodes that cannot take a change -----------------------------------------


def test_joint_initial_states_are_never_split(tmp_path):
    model = load(tmp_path, cfg=CFG + "\n[X, B].istate = 0.3 [1,1], 0.7 [0,0];\n")
    profiles = [prof(model, "init_cond", ",X,B,Out\nP1,1,1,1\n"), prof(model, "mutants", ",X\nP1,1\n")]
    result = personalize(model, "P1", profiles)
    skipped = {(s.node, s.method): s.reason for s in result.skipped}
    assert "declared jointly with B" in skipped[("X", "init_cond")]
    assert "declared jointly with X" in skipped[("B", "init_cond")]
    assert ("X", "mutants") in skipped  # the whole node is skipped: no half-applied mutant
    assert [(c.node, c.parameter) for c in result.changes] == [("Out", "istate")]


def test_rate_expressions_that_do_not_use_the_parameters_are_reported(tmp_path):
    bnd = BND + node_text("Y", "A", params=False)  # rates are 1 / 0, not $u_Y / $d_Y
    model = load(tmp_path, bnd=bnd, cfg=CFG + "\n$u_Y = 1;\n$d_Y = 1;\nY.is_internal = 1;\n")
    result = personalize(model, "P1", [prof(model, "mutants", ",Y\nP1,0\n")])
    assert result.changes == []
    assert "up rate expression does not use $u_Y" in result.skipped[0].reason


# -- applying the changes ----------------------------------------------------


def test_apply_changes_returns_a_patient_copy_and_leaves_the_generic_model_alone(model):
    result = personalize(model, "P1", [prof(model, "mutants", ",X\nP1,1\n")])
    patient = apply_changes(model, result.changes)
    assert float(patient.param["$d_X"]) == 0.0 and patient.network.get_istate()["X"][1] == 1.0
    assert model.simulation.param["$d_X"] == "1" and model.simulation.network.get_istate()["X"][1] == 0.5
    other = apply_changes(model, [])
    assert other.param["$d_X"] == "1"  # patients do not leak into each other


def test_a_locked_node_changes_the_simulated_phenotype(tmp_path):
    model = load(tmp_path, cfg=CFG.replace("sample_count = 100", "sample_count = 300"))

    def out_probability(csv_value):
        result = personalize(model, "P1", [prof(model, "mutants", f",X\nP1,{csv_value}\n")])
        row = apply_changes(model, result.changes).run().get_last_nodes_probtraj().to_dict("records")[0]
        return row.get("Out", 0.0)

    assert out_probability(1) > 0.9  # X locked ON drives Out
    assert out_probability(0) == 0.0  # X locked OFF
    row = model.simulation.run().get_last_nodes_probtraj().to_dict("records")[0]
    assert 0.0 < row["Out"] < 0.9  # the generic model is unchanged


# -- agreement with the original algorithm -----------------------------------


def original_personalization(cfg_text, plan):
    """The original script's edits on the .cfg text (same regexes, same order), in Python."""
    cfg = cfg_text

    def number(pattern_name):
        match = re.search(rf"^\${pattern_name} *= *([0-9.eE+-]+) *;", cfg, flags=re.M)
        return float(match.group(1))

    def sub_rate(name, new):
        nonlocal cfg
        cfg = re.sub(rf"{name} *= *[0-9.eE+-]*;", f"{name}={new};", cfg)

    def set_istate(node, value):
        nonlocal cfg
        cfg = re.sub(rf"^\[*{node}\]*\.istate.*\n?", "", cfg, flags=re.M)
        cfg += f"\n[{node}].istate = {value}[1], {1 - value}[0];"

    f = plan["f"]
    for node, value in plan["reset"].items():
        set_istate(node, value)
    for node, v in plan["init_cond"].items():
        set_istate(node, round(v, 5))
    for node, v in plan["rates_basic"].items():
        up = round(f ** (2 * v - 1), 5)
        down = round(1 / up, 5)
        sub_rate(f"u_{node}", up * number(f"u_{node}"))
        sub_rate(f"d_{node}", down * number(f"d_{node}"))
        set_istate(node, round(v, 5))
    advanced = plan["rates_advanced"]
    for target, (activators, inhibitors) in plan["graph"].items():
        held = [advanced[a] for a in activators if a in advanced]
        if held:
            sub_rate(f"u_{target}", round(f ** (2 * np.nanmean(held) - 1), 5) * number(f"u_{target}"))
        held = [advanced[i] for i in inhibitors if i in advanced]
        if held:
            sub_rate(f"d_{target}", round(f ** (2 * np.nanmean(held) - 1), 5) * number(f"d_{target}"))
    for node in plan["inputs"]:
        if node in advanced:
            set_istate(node, round(advanced[node], 5))
    for node, v in plan["mutants"].items():
        cfg = re.sub(rf"^\[*{node}\]*\.istate.*\n?", "", cfg, flags=re.M)
        if v == 0:
            sub_rate(f"u_{node}", 0)
            cfg += f"\n[{node}].istate=0[1], 1[0];"
        else:
            sub_rate(f"d_{node}", 0)
            cfg += f"\n[{node}].istate=1[1], 0[0];"
    params = {m[1]: float(m[2]) for m in re.finditer(r"^(\$[ud]_\w+) *= *([0-9.eE+-]+) *;", cfg, flags=re.M)}
    istates = {m[1]: float(m[2]) for m in re.finditer(r"^\[(\w+)\]\.istate *= *([0-9.eE+-]+) *\[1\]", cfg, flags=re.M)}
    return params, istates


def test_personalized_models_agree_with_the_original_algorithm_on_the_real_model():
    bnd = ROOT / "models" / "Montagud2021_Prostate_Cancer.bnd"
    cfg = ROOT / "models" / "Montagud2021_Prostate_Cancer.cfg"
    model = load_model(bnd, cfg)
    rng = np.random.default_rng(7)
    names = list(model.nodes)
    pick = lambda n: sorted(rng.choice(names, size=n, replace=False), key=names.index)  # noqa: E731
    sample = {
        "init_cond": {n: round(float(rng.random()), 3) for n in pick(30)},
        "rates_basic": {n: round(float(rng.random()), 3) for n in pick(30)},
        "rates_advanced": {n: round(float(rng.random()), 3) for n in pick(60)},
        "mutants": {n: float(rng.integers(0, 2)) for n in pick(10)},
    }

    def csv(kind):
        row = ",".join(str(sample[kind][n]) if n in sample[kind] else "NA" for n in names)
        return "," + ",".join(names) + "\nP1," + row + "\n"

    profiles = [prof(model, kind, csv(kind)) for kind in sample]
    result = personalize(model, "P1", profiles, rate_factor=100, reset_inputs_to=0.5)
    patient = apply_changes(model, result.changes)

    graph = {
        t: ([*i.regulation.activators, *i.regulation.dual], [*i.regulation.inhibitors, *i.regulation.dual])
        for t, i in model.nodes.items() if i.regulation
    }
    plan = {**sample, "f": 100.0, "graph": graph, "inputs": model.names(kind="input"),
            "reset": dict.fromkeys(model.names(kind="input"), 0.5)}
    expected_params, expected_istates = original_personalization(cfg.read_text(), plan)

    assert result.skipped == []
    assert len(result.changes) > 100  # the comparison is not trivially empty
    for name, value in expected_params.items():
        assert float(patient.param[name]) == pytest.approx(value, rel=1e-9, abs=1e-12), name
    for name, value in expected_istates.items():
        assert patient.network.get_istate()[name][1] == pytest.approx(value, abs=1e-9), name
    changed = {n: float(patient.param[n]) for n in expected_params if float(patient.param[n]) != 1.0}
    assert len(changed) > 20
