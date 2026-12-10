"""Screen results: treatments ranked per patient and across the cohort (spec 06).

Everything is read from the screen's journal on disk, so a ranking is the same whether the
screen is finished, cancelled or still going: simulations without a result are ``pending``
(or ``blocked`` when their patient's baseline failed), failed ones keep their error, and
none of them enters a statistic.

For a (patient, treatment) pair, the *delta* of an output is its final probability under the
treatment minus its final probability in the patient's untreated model, and the *score* is the
mean over the objective's outputs of the delta multiplied by +1 (``increase``) or -1
(``decrease``), so that a higher score is always closer to the goal (decision 3).
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field, replace

import numpy as np

from .treatments import Goal, Perturbation, ScreenRun, Treatment, read_screen_journal

PENDING, OK, FAILED, BLOCKED = 0, 1, 2, 3
STATE_NAMES = {PENDING: "pending", OK: "ok", FAILED: "failed", BLOCKED: "blocked"}


def noise_floor(sample_count: int) -> float:
    """About two standard errors of the difference of two probabilities, each estimated from
    ``sample_count`` independent samples (worst case, p = 0.5): a conservative bound on the noise
    in a change of one output (the simulations share a seed, which correlates them and lowers it)."""
    return math.sqrt(2.0 / sample_count)


@dataclass(frozen=True)
class TreatmentStats:
    """One treatment over the patients whose baseline and treated simulations both succeeded."""

    rank: int | None  # None when no patient has a result yet
    name: str
    perturbations: tuple[Perturbation, ...]
    n: int
    failed: int
    pending: int
    blocked: int
    mean_score: float | None
    median_score: float | None
    fraction_improved: float | None  # patients whose score is above min_effect
    mean_delta: dict[str, float | None]
    mean_outputs: dict[str, float | None]


@dataclass(frozen=True)
class PairResult:
    """One treatment for one patient."""

    rank: int | None
    name: str
    perturbations: tuple[Perturbation, ...]
    status: str  # ok | failed | pending | blocked
    outputs: dict[str, float | None]
    delta: dict[str, float | None]
    score: float | None
    error: str | None


@dataclass
class ScreenResults:
    screen: ScreenRun
    state: str
    patients: list[str]
    treatments: tuple[Treatment, ...]
    goals: tuple[Goal, ...]
    outputs: list[str]
    baseline: np.ndarray  # [patient, output]; NaN unless the baseline succeeded
    baseline_status: list[str]  # pending | ok | failed, per patient
    treated: np.ndarray  # [patient, treatment, output]; NaN unless the simulation succeeded
    status: np.ndarray  # [patient, treatment]: PENDING, OK, FAILED or BLOCKED
    errors: dict[tuple[int, int], str] = field(repr=False, default_factory=dict)
    baseline_errors: dict[int, str] = field(repr=False, default_factory=dict)

    # -- derived arrays ----------------------------------------------------

    @property
    def delta(self) -> np.ndarray:
        return self.treated - self.baseline[:, None, :]

    @property
    def score(self) -> np.ndarray:
        """[patient, treatment]: NaN where the pair or its baseline has no result."""
        signs = np.array([goal.sign for goal in self.goals], dtype=float)
        return (self.delta * signs).mean(axis=2)

    @property
    def run_id(self) -> str:
        return self.screen.run_id

    def baseline_counts(self) -> dict[str, int]:
        return {name: self.baseline_status.count(name) for name in ("ok", "failed", "pending")}

    def treated_counts(self) -> dict[str, int]:
        return {STATE_NAMES[code]: int((self.status == code).sum()) for code in (OK, FAILED, PENDING, BLOCKED)}

    def baseline_mean(self) -> dict[str, float | None]:
        ok = np.array([s == "ok" for s in self.baseline_status])
        return {o: (float(self.baseline[ok, k].mean()) if ok.any() else None) for k, o in enumerate(self.outputs)}

    # -- rankings --------------------------------------------------------

    def ranking(self, min_effect: float = 0.0) -> list[TreatmentStats]:
        """Treatments across the cohort, best mean score first; those with no result come last."""
        score, delta = self.score, self.delta
        rows = []
        for j, treatment in enumerate(self.treatments):
            valid = ~np.isnan(score[:, j])
            n = int(valid.sum())
            column = score[valid, j]
            rows.append(
                TreatmentStats(
                    rank=None,
                    name=treatment.name,
                    perturbations=treatment.perturbations,
                    n=n,
                    failed=int((self.status[:, j] == FAILED).sum()),
                    pending=int((self.status[:, j] == PENDING).sum()),
                    blocked=int((self.status[:, j] == BLOCKED).sum()),
                    mean_score=float(column.mean()) if n else None,
                    median_score=float(np.median(column)) if n else None,
                    fraction_improved=float((column > min_effect).mean()) if n else None,
                    mean_delta={o: float(delta[valid, j, k].mean()) if n else None for k, o in enumerate(self.outputs)},
                    mean_outputs={
                        o: float(self.treated[valid, j, k].mean()) if n else None for k, o in enumerate(self.outputs)
                    },
                )
            )
        order = sorted(range(len(rows)), key=lambda j: (rows[j].n == 0, -(rows[j].mean_score or 0.0), j))
        ranked = []
        position = 0
        for j in order:
            if rows[j].n:
                position += 1
            ranked.append(_replace_rank(rows[j], position if rows[j].n else None))
        return ranked

    def patient_ranking(self, patient: str) -> tuple[dict[str, float | None], str, list[PairResult]]:
        """The patient's baseline outputs and status, and every treatment, best score first."""
        i = self.patients.index(patient)
        score, delta = self.score, self.delta
        pairs = []
        for j, treatment in enumerate(self.treatments):
            state = STATE_NAMES[int(self.status[i, j])]
            has_score = not math.isnan(score[i, j])
            pairs.append(
                PairResult(
                    rank=None,
                    name=treatment.name,
                    perturbations=treatment.perturbations,
                    status=state,
                    outputs={o: _num(self.treated[i, j, k]) for k, o in enumerate(self.outputs)},
                    delta={o: _num(delta[i, j, k]) for k, o in enumerate(self.outputs)},
                    score=float(score[i, j]) if has_score else None,
                    error=self.errors.get((i, j)),
                )
            )
        order = sorted(range(len(pairs)), key=lambda j: (pairs[j].score is None, -(pairs[j].score or 0.0), j))
        ranked = []
        position = 0
        for j in order:
            if pairs[j].score is not None:
                position += 1
            ranked.append(_replace_rank(pairs[j], position if pairs[j].score is not None else None))
        baseline = {o: _num(self.baseline[i, k]) for k, o in enumerate(self.outputs)}
        return baseline, self.baseline_status[i], ranked


def _num(value: float) -> float | None:
    return None if math.isnan(value) else float(value)


def _replace_rank(row, rank: int | None):
    return replace(row, rank=rank)


def load_screen_results(screen: ScreenRun) -> ScreenResults:
    """Build the result arrays from the screen's journal."""
    plan = screen.plan
    patients = list(plan.patients)
    outputs = list(plan.outputs)
    baselines, treated_records = read_screen_journal(screen.journal_path)
    patient_index = {p: i for i, p in enumerate(patients)}
    treatment_index = {t.name: j for j, t in enumerate(plan.treatments)}

    baseline = np.full((len(patients), len(outputs)), np.nan)
    baseline_status = []
    baseline_errors: dict[int, str] = {}
    status = np.full((len(patients), len(plan.treatments)), PENDING, dtype=np.int8)
    for i, patient in enumerate(patients):
        record = baselines.get(patient)
        state = "pending" if record is None else record["status"]
        baseline_status.append(state)
        if state == "ok":
            baseline[i] = [record["outputs"][o] for o in outputs]
        elif state == "failed":
            status[i, :] = BLOCKED
            baseline_errors[i] = f"{record['error']} {record.get('diagnostic', '')}".strip()
    treated = np.full((len(patients), len(plan.treatments), len(outputs)), np.nan)
    errors: dict[tuple[int, int], str] = {}
    for (patient, name), record in treated_records.items():
        i, j = patient_index[patient], treatment_index[name]
        if record["status"] == "ok":
            status[i, j] = OK
            treated[i, j] = [record["outputs"][o] for o in outputs]
        else:
            status[i, j] = FAILED
            errors[(i, j)] = f"{record['error']} {record.get('diagnostic', '')}".strip()
    return ScreenResults(
        screen=screen,
        state=screen.status().state,
        patients=patients,
        treatments=plan.treatments,
        goals=plan.goals,
        outputs=outputs,
        baseline=baseline,
        baseline_status=baseline_status,
        treated=treated,
        status=status,
        errors=errors,
        baseline_errors=baseline_errors,
    )
