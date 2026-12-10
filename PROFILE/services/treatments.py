"""Treatment screening: simulate perturbations of personalized models (spec 06).

A *treatment* is a named set of node perturbations (full inhibition or activation) applied
**after** personalization, so it overrides what a patient's profile says about those nodes.
A *screen* simulates, for each patient, the untreated personalized model (the baseline) and
every treated one, with the same settings and seed (spec 04, decision 4), so that the only
difference between a treated and an untreated model is the treatment.

A perturbation locks the node with pyMaBoSS's ``mutate`` (``OFF`` for an inhibition, ``ON``
for an activation), the same encoding as the MaBoSS server's ``simulate_mutation``. It works
on any node, including those without ``$u_X``/``$d_X`` parameters, and it overrides the
node's rates whatever the profile did to them. The node's initial state is set to the locked
value, as the ``mutants`` personalization method does.

Files of a screen (flat, inside the session's artifact directory):

* ``screen_<id>_manifest.json``: what was run, rewritten atomically at each state change;
* ``screen_<id>_results.jsonl``: append-only journal, one record per finished simulation (the
  last record of a (patient, treatment) pair wins, so a retry supersedes a failure).
"""
from __future__ import annotations

import itertools
import logging
import time
from collections.abc import Sequence
from dataclasses import dataclass, field
from pathlib import Path

from mcp_biomodelling_servers.timestamps import utc_now

from .cohort import (
    MAX_DIAGNOSTIC_CHARS,
    MAX_REPORTED_FAILURES,
    CohortSettings,
    Cost,
    SimulationFailure,
    check_outputs,
    check_workers,
    estimate_cost,
    execute_simulation,
    plan_warnings,
    resolve_settings,
    select_patients,
    zero_coverage,
)
from .model import LoadedModel
from .personalize import apply_changes, personalize
from .profiles import Profile
from .runs import BackgroundRun, read_records

logger = logging.getLogger(__name__)

EFFECTS = ("inhibit", "activate")
DIRECTIONS = ("increase", "decrease")
MODES = ("single", "pairs")
MAX_TREATMENTS = 500
MAX_PERTURBATIONS = 5  # nodes in one treatment
MAX_PAIR_CANDIDATES = 20  # decision 4: 20 nodes give 190 pairs
INTERPRETATION_GUARD = (
    "These are model predictions: a simulated change in a phenotype probability does not establish "
    "that a drug or a patient would respond this way."
)


# ---------------------------------------------------------------------------
# Treatments and goals
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class Perturbation:
    node: str
    effect: str  # inhibit | activate
    strength: float = 1.0  # decision 2: only 1.0 (full) in this version

    @property
    def lock(self) -> str:
        """The pyMaBoSS mutation: an inhibited node is locked OFF, an activated one ON."""
        return "OFF" if self.effect == "inhibit" else "ON"


@dataclass(frozen=True)
class Treatment:
    name: str
    perturbations: tuple[Perturbation, ...]

    @property
    def nodes(self) -> tuple[str, ...]:
        return tuple(p.node for p in self.perturbations)


@dataclass(frozen=True)
class Goal:
    """What a treatment should do to one output: raise or lower its probability of being ON."""

    output: str
    direction: str  # increase | decrease

    @property
    def sign(self) -> int:
        return 1 if self.direction == "increase" else -1


def default_name(perturbations: tuple[Perturbation, ...] | list[Perturbation]) -> str:
    return " + ".join(f"{p.effect} {p.node}" for p in perturbations)


def validate_treatments(model: LoadedModel, treatments: list[Treatment]) -> None:
    """Check names, nodes, effects and strengths; refuse repeated treatments. Raises ``ValueError``."""
    if not treatments:
        raise ValueError("A screen needs at least one treatment.")
    if len(treatments) > MAX_TREATMENTS:
        raise ValueError(
            f"{len(treatments)} treatments is above the limit of {MAX_TREATMENTS}; screen fewer candidate nodes."
        )
    names: set[str] = set()
    shapes: dict[frozenset, str] = {}
    for treatment in treatments:
        label = f"Treatment {treatment.name!r}"
        if not treatment.name.strip():
            raise ValueError("Treatment names cannot be empty.")
        if treatment.name in names:
            raise ValueError(f"Two treatments are named {treatment.name!r}; names must be unique.")
        names.add(treatment.name)
        if not 1 <= len(treatment.perturbations) <= MAX_PERTURBATIONS:
            raise ValueError(f"{label} must perturb between 1 and {MAX_PERTURBATIONS} nodes.")
        unknown = [p.node for p in treatment.perturbations if p.node not in model.nodes]
        if unknown:
            raise ValueError(f"{label}: unknown node(s) {', '.join(unknown)}. Page through nodes with inspect_model().")
        if len(set(treatment.nodes)) != len(treatment.nodes):
            raise ValueError(f"{label} perturbs the same node twice.")
        for p in treatment.perturbations:
            if p.effect not in EFFECTS:
                raise ValueError(f"{label}: effect must be 'inhibit' or 'activate', got {p.effect!r}.")
            if p.strength != 1.0:
                raise ValueError(
                    f"{label}: strength must be 1.0 (full inhibition or activation); partial effects are not "
                    "supported in this version."
                )
        shape = frozenset((p.node, p.effect) for p in treatment.perturbations)
        if shape in shapes:
            raise ValueError(f"Treatments {shapes[shape]!r} and {treatment.name!r} perturb the same nodes the same way.")
        shapes[shape] = treatment.name


def generate_treatments(model: LoadedModel, nodes: list[str], mode: str, effect: str) -> list[Treatment]:
    """One treatment per candidate node (``single``), or one per pair of them (``pairs``)."""
    if mode not in MODES:
        raise ValueError(f"mode must be 'single' or 'pairs', got {mode!r}.")
    if effect not in EFFECTS:
        raise ValueError(f"effect must be 'inhibit' or 'activate', got {effect!r}.")
    candidates = list(dict.fromkeys(nodes))
    unknown = [n for n in candidates if n not in model.nodes]
    if unknown:
        raise ValueError(f"Unknown candidate node(s): {', '.join(unknown)}. Page through nodes with inspect_model().")
    if mode == "pairs":
        if not 2 <= len(candidates) <= MAX_PAIR_CANDIDATES:
            raise ValueError(
                f"A pair screen takes between 2 and {MAX_PAIR_CANDIDATES} candidate nodes (got {len(candidates)}): "
                f"{MAX_PAIR_CANDIDATES} nodes already give {MAX_PAIR_CANDIDATES * (MAX_PAIR_CANDIDATES - 1) // 2} pairs."
            )
        groups: list[tuple[str, ...]] = list(itertools.combinations(candidates, 2))
    else:
        if not candidates:
            raise ValueError("candidate_nodes is empty.")
        groups = [(node,) for node in candidates]
    treatments = []
    for group in groups:
        perturbations = tuple(Perturbation(node, effect) for node in group)
        treatments.append(Treatment(default_name(perturbations), perturbations))
    return treatments


def apply_treatment(simulation, treatment: Treatment) -> None:
    """Lock the treatment's nodes on ``simulation`` (a personalized copy of the generic model)."""
    network = simulation.network
    joint = {node for key in network.get_istate() if isinstance(key, tuple) for node in key}
    for p in treatment.perturbations:
        simulation.mutate(p.node, p.lock)
        if p.node not in joint:  # a jointly declared initial state is left alone: the lock still holds
            network.set_istate(p.node, [1, 0] if p.effect == "inhibit" else [0, 1])


# ---------------------------------------------------------------------------
# Planning
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class ScreenPlan:
    profiles: tuple[Profile, ...]
    rate_factor: float | None
    reset_inputs_to: float | None
    settings: CohortSettings
    patients: tuple[str, ...]  # in the first profile's order
    treatments: tuple[Treatment, ...]
    goals: tuple[Goal, ...]
    workers: int
    source_cohort_run_id: str | None = None  # the cohort run whose personalization and settings were reused

    @property
    def outputs(self) -> tuple[str, ...]:
        return tuple(goal.output for goal in self.goals)

    @property
    def simulation_count(self) -> int:
        return len(self.patients) * (len(self.treatments) + 1)  # the baseline of each patient, and every treatment


@dataclass
class ScreenPlanReport:
    cost: Cost
    excluded_patients: list[str]
    patients_without_values: list[str]
    warnings: list[str] = field(default_factory=list)


def plan_screen(
    model: LoadedModel,
    profiles: list[Profile],
    goals: list[Goal],
    *,
    treatments: list[Treatment] | None = None,
    candidate_nodes: list[str] | None = None,
    mode: str = "single",
    effect: str = "inhibit",
    rate_factor: float | None = None,
    reset_inputs_to: float | None = None,
    patients: list[str] | None = None,
    first_n: int | None = None,
    sample_count: int | None = None,
    max_time: float | None = None,
    time_tick: float | None = None,
    seed: int | None = None,
    workers: int | None = None,
    source_cohort_run_id: str | None = None,
) -> tuple[ScreenPlan, ScreenPlanReport]:
    """Validate a screen request and return the plan with its cost. Starts nothing."""
    if not profiles:
        raise ValueError("A screen needs at least one profile (see load_profile), or a cohort run to reuse.")
    if (treatments is None) == (candidate_nodes is None):
        raise ValueError("Give either treatments (an explicit list) or candidate_nodes (with mode), not both and not neither.")
    if not goals:
        raise ValueError("A screen needs an objective: at least one output with a direction (increase or decrease).")
    for goal in goals:
        if goal.direction not in DIRECTIONS:
            raise ValueError(f"direction must be 'increase' or 'decrease', got {goal.direction!r} for {goal.output}.")
    check_outputs(model, [goal.output for goal in goals])
    pool = check_workers(workers)
    selected, excluded = select_patients(profiles, patients, first_n)
    chosen = treatments if treatments is not None else generate_treatments(model, candidate_nodes or [], mode, effect)
    validate_treatments(model, chosen)

    settings = resolve_settings(model, sample_count=sample_count, max_time=max_time, time_tick=time_tick, seed=seed)
    # Fails early on bad rate_factor / reset_inputs_to, and tells what the first patient gets.
    probe = personalize(model, selected[0], profiles, rate_factor=rate_factor, reset_inputs_to=reset_inputs_to)

    plan = ScreenPlan(
        profiles=tuple(profiles),
        rate_factor=rate_factor,
        reset_inputs_to=reset_inputs_to,
        settings=settings,
        patients=tuple(selected),
        treatments=tuple(chosen),
        goals=tuple(goals),
        workers=pool,
        source_cohort_run_id=source_cohort_run_id,
    )
    zero = zero_coverage(profiles, selected)
    warnings = plan_warnings(model, plan.outputs, probe, excluded, zero, same_as="the generic model")
    locked_outputs = sorted({node for t in chosen for node in t.nodes} & set(plan.outputs))
    if locked_outputs:
        affected = sum(1 for t in chosen if set(t.nodes) & set(locked_outputs))
        warnings.append(
            f"{', '.join(locked_outputs)} is both an objective output and a perturbed node ({affected} treatment(s)): "
            "a locked output takes the value of the lock, so its change reflects the lock, not an effect on the network."
        )
    report = ScreenPlanReport(
        cost=estimate_cost(plan.simulation_count, settings, len(model.nodes)),
        excluded_patients=excluded,
        patients_without_values=zero,
        warnings=warnings,
    )
    return plan, report


# ---------------------------------------------------------------------------
# Simulating one (patient, treatment) pair
# ---------------------------------------------------------------------------

BASELINE = "baseline"
TREATED = "treated"


def _record_base(patient_index: int, patient_id: str, treatment_index: int | None, treatment: Treatment | None) -> dict:
    return {
        "kind": BASELINE if treatment is None else TREATED,
        "index": patient_index,
        "patient_id": patient_id,
        "treatment": None if treatment is None else treatment.name,
        "treatment_index": treatment_index,
    }


def simulate_pair(
    model: LoadedModel, plan: ScreenPlan, patient_index: int, patient_id: str, treatment_index: int | None
) -> dict:
    """Personalize ``patient_id``, apply a treatment (``None``: none, the baseline) and simulate.

    Never raises: any failure becomes a ``failed`` record, so one pair cannot stop a screen.
    """
    started = time.monotonic()
    treatment = None if treatment_index is None else plan.treatments[treatment_index]
    base = _record_base(patient_index, patient_id, treatment_index, treatment)
    try:
        change = personalize(
            model, patient_id, list(plan.profiles), rate_factor=plan.rate_factor, reset_inputs_to=plan.reset_inputs_to
        )
        simulation = apply_changes(model, change.changes)
        if treatment is not None:
            apply_treatment(simulation, treatment)
        found = execute_simulation(simulation, plan.outputs, plan.settings)
    except SimulationFailure as failure:
        error, diagnostic = failure.error, failure.diagnostic
    except Exception as exc:  # noqa: BLE001 - recorded, not raised
        logger.warning("Screen simulation failed for %s / %s: %s", patient_id, base["treatment"], exc)
        error, diagnostic = f"{type(exc).__name__}: {exc}", ""
    else:
        return {
            **base,
            "status": "ok",
            "outputs": found["outputs"],
            "final_time": found["final_time"],
            "changes": len(change.changes),
            "skipped": len(change.skipped),
            "seconds": round(time.monotonic() - started, 3),
            "finished_at": utc_now().isoformat(),
        }
    return {
        **base,
        "status": "failed",
        "outputs": None,
        "error": error,
        "diagnostic": diagnostic[-MAX_DIAGNOSTIC_CHARS:],
        "seconds": round(time.monotonic() - started, 3),
        "finished_at": utc_now().isoformat(),
    }


def read_screen_journal(path: Path) -> tuple[dict[str, dict], dict[tuple[str, str], dict]]:
    """Return the baseline records by patient and the treated records by (patient, treatment).

    The last record of each wins; a final line cut short by a crash is ignored.
    """
    baselines: dict[str, dict] = {}
    treated: dict[tuple[str, str], dict] = {}
    for record in read_records(path):
        if record.get("kind") == BASELINE:
            baselines[record["patient_id"]] = record
        else:
            treated[(record["patient_id"], record["treatment"])] = record
    return baselines, treated


# ---------------------------------------------------------------------------
# A screen
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class ScreenStatus:
    screen_id: str
    state: str  # running | completed | cancelled | failed
    patients: int
    treatments: int
    baselines_done: int
    baselines_failed: int
    baselines_pending: int
    treated_total: int
    treated_done: int
    treated_failed: int
    treated_pending: int
    treated_blocked: int  # treated simulations of patients whose baseline failed: not simulated
    elapsed_seconds: float
    eta_seconds: float | None
    workers: int
    attempts: int
    failures: list[dict]
    failed_total: int
    error: str | None
    manifest_file: str
    journal_file: str


class ScreenRun(BackgroundRun):
    """One treatment screen: its plan, its files, and the background thread working through it."""

    label = "Treatment screen"
    status_tool = "get_screen_status"
    cancel_tool = "cancel_screen"

    def __init__(self, screen_id: str, session_id: str, model: LoadedModel, plan: ScreenPlan, directory: Path) -> None:
        super().__init__(screen_id, session_id, model, directory, prefix="screen")
        self.plan = plan
        self._baselines: dict[str, dict] = {}
        self._treated: dict[tuple[str, str], dict] = {}

    @property
    def screen_id(self) -> str:
        return self.run_id

    # -- resume ----------------------------------------------------------

    def resume(self, model: LoadedModel, profiles: dict[str, Profile]) -> int:
        """Simulate again what is missing or failed; returns how many simulations remain.

        The screen is rebuilt from its journal and checked, by hash, against the model and the
        profiles it was started with. A patient whose baseline failed gets it retried, and its
        treatments are simulated once it succeeds.
        """
        with self._lock:
            if self.active:
                raise ValueError(f"Treatment screen {self.run_id} is still running.")
            if model.revision != self.model.revision:
                raise ValueError("The session's model is not the one this screen was started with.")
            for profile in self.plan.profiles:
                current = profiles.get(profile.name)
                if current is None or current.content_hash != profile.content_hash:
                    raise ValueError(f"Profile {profile.name!r} is no longer the one this screen was started with.")
            self._load_journal()
            remaining = len(self._missing_baselines()) + sum(
                1
                for patient in self.plan.patients
                for treatment in self.plan.treatments
                if self._treated.get((patient, treatment.name), {}).get("status") != "ok"
            )
            if not remaining:
                raise ValueError("Nothing to resume: every simulation of this screen succeeded.")
            self._restart()
            return remaining

    # -- state -----------------------------------------------------------

    def _load_journal(self) -> None:
        self._baselines, self._treated = read_screen_journal(self.journal_path)

    def _baseline_ok(self, patient: str) -> bool:
        return self._baselines.get(patient, {}).get("status") == "ok"

    def _missing_baselines(self) -> list[tuple[int, str]]:
        return [(i, p) for i, p in enumerate(self.plan.patients) if not self._baseline_ok(p)]

    def _missing_treated(self) -> list[tuple[int, str, int]]:
        """Treated simulations still to do, patient by patient, for patients with a baseline."""
        return [
            (i, patient, j)
            for i, patient in enumerate(self.plan.patients)
            if self._baseline_ok(patient)
            for j, treatment in enumerate(self.plan.treatments)
            if self._treated.get((patient, treatment.name), {}).get("status") != "ok"
        ]

    def status(self) -> ScreenStatus:
        with self._lock:
            plan = self.plan
            baselines_ok = sum(1 for p in plan.patients if self._baseline_ok(p))
            blocked_patients = {p for p in plan.patients if self._baselines.get(p, {}).get("status") == "failed"}
            baselines_failed = len(blocked_patients)
            treated_ok = treated_failed = blocked_done = 0
            for (patient, _), record in self._treated.items():
                if record["status"] == "ok":
                    treated_ok += 1
                else:
                    treated_failed += 1
                blocked_done += patient in blocked_patients
            total = len(plan.patients) * len(plan.treatments)
            blocked = len(blocked_patients) * len(plan.treatments) - blocked_done
            pending = total - treated_ok - treated_failed - blocked
            baselines_pending = len(plan.patients) - baselines_ok - baselines_failed
            failures = [
                {"patient_id": r["patient_id"], "treatment": r["treatment"], "error": r["error"], "diagnostic": r.get("diagnostic", "")}
                for r in sorted(
                    [*self._baselines.values(), *self._treated.values()],
                    key=lambda r: (r["index"], -1 if r["treatment_index"] is None else r["treatment_index"]),
                )
                if r["status"] == "failed"
            ]
            eta = self.eta_seconds(baselines_pending + pending)
            return ScreenStatus(
                screen_id=self.run_id,
                state=self.state,
                patients=len(plan.patients),
                treatments=len(plan.treatments),
                baselines_done=baselines_ok,
                baselines_failed=baselines_failed,
                baselines_pending=baselines_pending,
                treated_total=total,
                treated_done=treated_ok,
                treated_failed=treated_failed,
                treated_pending=pending,
                treated_blocked=blocked,
                elapsed_seconds=round(self.elapsed_seconds(), 1),
                eta_seconds=None if eta is None else round(eta, 1),
                workers=plan.workers,
                attempts=len(self.attempts),
                failures=failures[:MAX_REPORTED_FAILURES],
                failed_total=len(failures),
                error=self.error,
                manifest_file=str(self.manifest_path),
                journal_file=str(self.journal_path),
            )

    # -- the work --------------------------------------------------------

    def _record(self, record: dict) -> None:
        self._append_journal(record)
        with self._lock:
            if record["kind"] == BASELINE:
                self._baselines[record["patient_id"]] = record
            else:
                self._treated[(record["patient_id"], record["treatment"])] = record
            self._attempt_done += 1

    def _work(self) -> None:
        try:
            def simulate(unit: tuple[int, str, int | None]) -> dict:
                index, patient, treatment_index = unit
                return simulate_pair(self.model, self.plan, index, patient, treatment_index)

            # Phase 1: the untreated baselines. Without them nothing can be compared.
            units: Sequence[tuple[int, str, int | None]] = [(i, p, None) for i, p in self._missing_baselines()]
            if self._run_pool(units, simulate, self._record, self.plan.workers):
                self._finish("cancelled")
                return
            with self._lock:
                usable = [p for p in self.plan.patients if self._baseline_ok(p)]
                first_error = next((r for r in self._baselines.values() if r["status"] == "failed"), None)
            if not usable:
                detail = f" First error: {first_error['error']} {first_error.get('diagnostic', '')}".rstrip() if first_error else ""
                self._finish("failed", "No untreated baseline simulation succeeded, so no treatment can be compared." + detail)
                return
            # Phase 2: every treatment, for the patients that have a baseline.
            with self._lock:
                units = self._missing_treated()
            stopped_early = self._run_pool(units, simulate, self._record, self.plan.workers)
            self._finish("cancelled" if stopped_early else "completed")
        except Exception as exc:  # noqa: BLE001 - the screen must end in a recorded state
            logger.exception("Treatment screen %s crashed", self.run_id)
            self._finish("failed", f"Internal error: {type(exc).__name__}: {exc}")

    # -- manifest --------------------------------------------------------

    def _manifest(self) -> dict:
        plan = self.plan
        return {
            **self._manifest_common(),
            "screen_id": self.run_id,
            "source_cohort_run_id": plan.source_cohort_run_id,
            "profiles": [{"name": p.name, "kind": p.kind, "hash": p.content_hash} for p in plan.profiles],
            "rate_factor": plan.rate_factor,
            "reset_inputs_to": plan.reset_inputs_to,
            "objective": [{"output": g.output, "direction": g.direction} for g in plan.goals],
            "outputs": list(plan.outputs),
            "treatments": [
                {
                    "name": t.name,
                    "perturbations": [{"node": p.node, "effect": p.effect, "strength": p.strength} for p in t.perturbations],
                }
                for t in plan.treatments
            ],
            "settings": {
                "sample_count": plan.settings.sample_count,
                "max_time": plan.settings.max_time,
                "time_tick": plan.settings.time_tick,
                "seed": plan.settings.seed,
                "thread_count": plan.settings.thread_count,
            },
            "workers": plan.workers,
            "patients": list(plan.patients),
        }
