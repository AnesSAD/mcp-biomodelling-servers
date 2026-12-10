"""Personalize the generic model with one patient's profile values (spec 03).

Personalization is split in two so that what is previewed is what is simulated:

* :func:`personalize` computes the list of :class:`Change` for one patient. It
  reads the generic model and the profile values and modifies nothing.
* :func:`apply_changes` replays that list on a copy of the generic simulation.

The four methods follow ``Scripts/Simulations/MaBoSS_specific.py`` of reference
commit ``87db279``, including its rounding (5 decimals) and its order:
``init_cond`` -> ``rates_basic`` -> ``rates_advanced`` -> ``mutants``. As in the
original, every method reads the *current* value, so a later method acts on what
an earlier one wrote. Nodes that cannot take a change are skipped and reported,
where the original would crash or silently do nothing.

Ported from sysbio-curie/PROFILE, (c) 2018 Computational Systems Biology of
Cancer at Institut Curie, BSD 3-Clause: see ``PROFILE/LICENSE-PROFILE``.
"""
from __future__ import annotations

import math
from copy import copy
from dataclasses import dataclass, field
from typing import Literal

import numpy as np

from .model import LoadedModel
from .profiles import Profile

Method = Literal["reset_inputs", "init_cond", "rates_basic", "rates_advanced", "mutants"]
METHODS: tuple[Method, ...] = ("reset_inputs", "init_cond", "rates_basic", "rates_advanced", "mutants")
RATE_KINDS = ("rates_basic", "rates_advanced")
DECIMALS = 5
ISTATE = "istate"


@dataclass(frozen=True)
class Change:
    """One edit of the model: a ``$u_X``/``$d_X`` parameter, or ``istate`` (P(X = 1))."""

    node: str
    parameter: str
    before: float | None
    after: float
    method: Method
    note: str | None = None


@dataclass(frozen=True)
class Skipped:
    """A value the profile holds for ``node`` that could not be applied."""

    node: str
    method: Method
    reason: str


@dataclass
class Personalization:
    patient_id: str
    changes: list[Change] = field(default_factory=list)
    skipped: list[Skipped] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)


def validate_rate_factor(rate_factor: float | None) -> float:
    """Return ``f`` when it is usable: ``f > 1`` and not so large that 1/f rounds to 0."""
    if rate_factor is None:
        raise ValueError(
            "rate_factor is required for rates_basic and rates_advanced profiles "
            "(the papers use 100: rates then range from 1/100 to 100 times their base value)."
        )
    if not math.isfinite(rate_factor) or rate_factor <= 1:
        raise ValueError(f"rate_factor must be greater than 1, got {rate_factor}.")
    if round(1 / rate_factor, DECIMALS) == 0:
        raise ValueError(
            f"rate_factor {rate_factor:g} is too large: 1/f rounds to 0 at {DECIMALS} decimals, "
            "which would switch rates off."
        )
    return float(rate_factor)


def _multiplier(rate_factor: float, value: float) -> float:
    return round(rate_factor ** (2 * value - 1), DECIMALS)


class _State:
    """The model's parameters and initial states as they evolve through the methods."""

    def __init__(self, model: LoadedModel, patient_id: str) -> None:
        simulation = model.simulation
        self.model = model
        self.network = simulation.network
        self.params = dict(simulation.param)
        self.istate: dict[str, float] = {}
        self.joint: dict[str, tuple[str, ...]] = {}
        for key, distribution in self.network.get_istate().items():
            if isinstance(key, tuple):
                for node in key:
                    self.joint[node] = key
            else:
                self.istate[key] = float(distribution.get(1, 0.0))
        self.result = Personalization(patient_id)

    # -- reading ---------------------------------------------------------

    def _rate_problem(self, node: str, directions: str) -> str | None:
        """Why ``node`` cannot take a change of its ``u``/``d`` parameters, or ``None``."""
        if not self.model.nodes[node].has_rate_parameters:
            return "node has no $u_/$d_ rate parameters"
        for direction in directions:
            name = f"${direction}_{node}"
            expression = str(getattr(self.network[node], "rt_up" if direction == "u" else "rt_down"))
            if name not in expression:
                return f"the {'up' if direction == 'u' else 'down'} rate expression does not use {name}"
            try:
                float(self.params[name])
            except (TypeError, ValueError):
                return f"{name} is not a plain number ({self.params[name]!r})"
        return None

    def _istate_problem(self, node: str) -> str | None:
        group = self.joint.get(node)
        if group is None:
            return None
        others = ", ".join(n for n in group if n != node)
        return f"its initial state is declared jointly with {others}, which this server does not edit"

    def rate(self, node: str, direction: str) -> float:
        return float(self.params[f"${direction}_{node}"])

    # -- writing ---------------------------------------------------------

    def skip(self, node: str, method: Method, reason: str) -> None:
        self.result.skipped.append(Skipped(node, method, reason))

    def set_rate(self, node: str, direction: str, after: float, method: Method, note: str | None = None) -> None:
        name = f"${direction}_{node}"
        self.result.changes.append(Change(node, name, float(self.params[name]), after, method, note))
        self.params[name] = after

    def set_istate(self, node: str, probability: float, method: Method, note: str | None = None) -> None:
        self.result.changes.append(Change(node, ISTATE, self.istate.get(node), probability, method, note))
        self.istate[node] = probability


def _constant_value(model: LoadedModel, node: str) -> int:
    return int("".join(ch for ch in model.nodes[node].rule if ch in "01"))


def _reset_inputs(state: _State, value: float) -> None:
    """Preparation of the original: inputs start at ``value``, constants at their value."""
    model = state.model
    for node, info in model.nodes.items():
        if info.kind not in ("input", "constant"):
            continue
        problem = state._istate_problem(node)
        if problem:
            state.skip(node, "reset_inputs", problem)
            continue
        target = float(value) if info.kind == "input" else float(_constant_value(model, node))
        state.set_istate(node, target, "reset_inputs")


def _init_cond(state: _State, values: dict[str, float]) -> None:
    for node, value in values.items():
        problem = state._istate_problem(node)
        if problem:
            state.skip(node, "init_cond", problem)
        else:
            state.set_istate(node, round(value, DECIMALS), "init_cond")


def _rates_basic(state: _State, values: dict[str, float], rate_factor: float) -> None:
    for node, value in values.items():
        problem = state._rate_problem(node, "ud") or state._istate_problem(node)
        if problem:
            state.skip(node, "rates_basic", problem)
            continue
        up = _multiplier(rate_factor, value)
        down = round(1 / up, DECIMALS)
        state.set_rate(node, "u", up * state.rate(node, "u"), "rates_basic")
        state.set_rate(node, "d", down * state.rate(node, "d"), "rates_basic")
        state.set_istate(node, round(value, DECIMALS), "rates_basic")


def _rates_advanced(state: _State, values: dict[str, float], rate_factor: float) -> None:
    """Rates of a node follow the mean value of its regulators that the profile holds.

    Activators scale ``$u_T`` and inhibitors scale ``$d_T``; dual regulators count as
    both (spec 03, decision 3). Input nodes in the profile also get it as initial state.
    """
    model = state.model
    dual_seen: set[str] = set()
    for target, info in model.nodes.items():
        regulation = info.regulation
        if regulation is None:
            continue
        for direction, roles in (("u", regulation.activators), ("d", regulation.inhibitors)):
            regulators = [*roles, *regulation.dual]
            held = [values[r] for r in regulators if r in values]
            if not held:
                continue
            problem = state._rate_problem(target, direction)
            if problem:
                state.skip(target, "rates_advanced", problem)
                continue
            duals = [r for r in regulation.dual if r in values]
            note = f"dual regulator(s) counted as both activator and inhibitor: {', '.join(duals)}" if duals else None
            dual_seen.update(duals)
            factor = _multiplier(rate_factor, float(np.nanmean(held)))
            state.set_rate(target, direction, factor * state.rate(target, direction), "rates_advanced", note)
    for node in model.names(kind="input"):
        if node in values:
            problem = state._istate_problem(node)
            if problem:
                state.skip(node, "rates_advanced", problem)
            else:
                state.set_istate(node, round(values[node], DECIMALS), "rates_advanced")
    if dual_seen:
        state.result.notes.append(
            "rates_advanced: dual (non-monotone) regulators were counted as both activator and "
            f"inhibitor: {', '.join(sorted(dual_seen))}."
        )


def _mutants(state: _State, values: dict[str, float]) -> None:
    """0 locks the node OFF (``$u = 0``), 1 locks it ON (``$d = 0``), plus the initial state."""
    for node, value in values.items():
        direction = "u" if value == 0 else "d"
        problem = state._rate_problem(node, direction) or state._istate_problem(node)
        if problem:
            state.skip(node, "mutants", problem)
            continue
        state.set_rate(node, direction, 0.0, "mutants")
        state.set_istate(node, float(value), "mutants")


def patient_values(profile: Profile, patient_id: str) -> dict[str, float]:
    """The patient's non-missing values, in model node order."""
    if patient_id not in profile.frame.index:
        raise ValueError(
            f"Patient {patient_id!r} is not in profile {profile.name!r}. A cohort only contains "
            "patients present in every profile it combines (see list_profiles)."
        )
    row = profile.frame.loc[patient_id]
    return {node: float(value) for node, value in row.items() if not math.isnan(value)}


def personalize(
    model: LoadedModel,
    patient_id: str,
    profiles: list[Profile],
    *,
    rate_factor: float | None = None,
    reset_inputs_to: float | None = None,
) -> Personalization:
    """List every change that turns the generic model into ``patient_id``'s model.

    ``profiles`` holds at most one profile per kind. ``reset_inputs_to`` reproduces the
    original preparation (inputs at that probability, constants at their value) instead of
    keeping the ``.cfg`` initial states. Nothing is modified.
    """
    kinds = [profile.kind for profile in profiles]
    repeated = sorted({kind for kind in kinds if kinds.count(kind) > 1})
    if repeated:
        raise ValueError(f"Combine at most one profile per kind; more than one of kind: {', '.join(repeated)}.")
    for profile in profiles:
        if profile.model_revision != model.revision:
            raise ValueError(f"Profile {profile.name!r} was validated against a different model revision.")
    if reset_inputs_to is not None and not 0 <= reset_inputs_to <= 1:
        raise ValueError(f"reset_inputs_to must be between 0 and 1, got {reset_inputs_to}.")
    uses_rates = any(kind in RATE_KINDS for kind in kinds)
    factor = validate_rate_factor(rate_factor) if uses_rates else None

    by_kind = {profile.kind: profile for profile in profiles}
    values = {kind: patient_values(profile, patient_id) for kind, profile in by_kind.items()}
    state = _State(model, patient_id)
    if rate_factor is not None and not uses_rates:
        state.result.notes.append("rate_factor was given but no rates_basic or rates_advanced profile uses it.")
    if reset_inputs_to is not None:
        _reset_inputs(state, reset_inputs_to)
    if "init_cond" in values:
        _init_cond(state, values["init_cond"])
    if "rates_basic" in values:
        assert factor is not None
        _rates_basic(state, values["rates_basic"], factor)
    if "rates_advanced" in values:
        assert factor is not None
        _rates_advanced(state, values["rates_advanced"], factor)
    if "mutants" in values:
        _mutants(state, values["mutants"])
    return state.result


def apply_changes(model: LoadedModel, changes: list[Change]):
    """Return a copy of the generic simulation with ``changes`` applied, in order.

    The generic model is never modified, including by later calls such as ``mutate`` on the
    copy (which appends to the simulation's mutation list). Each ``istate`` change sets
    P(node = 1) and P(node = 0) = 1 - P(node = 1).
    """
    base = model.simulation
    simulation = copy(base)
    simulation.network = base.network.copy()
    simulation.param = copy(base.param)
    simulation.mutations = list(base.mutations)
    simulation.mutationTypes = dict(base.mutationTypes)
    for change in changes:
        if change.parameter == ISTATE:
            simulation.network.set_istate(change.node, [1 - change.after, change.after])
        else:
            simulation.param[change.parameter] = change.after
    return simulation
