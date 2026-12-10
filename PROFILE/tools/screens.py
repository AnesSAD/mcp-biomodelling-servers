"""Treatment screening tools (spec 06): start, follow, cancel, resume and read a screen."""
from __future__ import annotations

import math
from pathlib import Path
from typing import Annotated, Literal

from mcp.types import CallToolResult
from pydantic import Field

from mcp_biomodelling_servers.artifact_manager import get_artifact_dir
from mcp_biomodelling_servers.structured_outputs import structured_report

from ..app import tool
from ..contracts import IDEMPOTENT as _IDEMPOTENT_TOOL
from ..contracts import NON_IDEMPOTENT as _NON_IDEMPOTENT_TOOL
from ..contracts import READ_ONLY as _READ_ONLY_TOOL
from ..contracts import GoalInput, NonEmptyString, TreatmentInput
from ..locking import session_locked as _session_locked
from ..outputs import (
    EFFECT,
    SCREEN_VIEW,
    BaselineCounts,
    CohortCostSummary,
    CohortSettingsSummary,
    GoalRecord,
    NameList,
    PatientTreatmentRow,
    PerturbationRecord,
    ProfileRef,
    ScreenFailure,
    ScreenResultsResult,
    ScreenStartResult,
    ScreenStatusResult,
    TreatedCounts,
    TreatmentRanking,
    TreatmentRecord,
)
from ..services import screen_results as R
from ..services.cohort import MAX_OUTPUTS, new_run_id
from ..services.treatments import (
    INTERPRETATION_GUARD,
    MAX_PAIR_CANDIDATES,
    MAX_TREATMENTS,
    Goal,
    Perturbation,
    ScreenRun,
    ScreenStatus,
    Treatment,
    default_name,
    plan_screen,
)
from ..session_manager import ensure_session
from .cohort import MAX_PATIENT_IDS, _duration

_SERVER_ROOT = Path(__file__).parent.parent
MAX_PAGE = 100
SHOWN_DECIMALS = 3


def _num(value: float | None) -> float | None:
    return None if value is None or math.isnan(value) else float(value)


def _fmt(value: float | None, signed: bool = False) -> str:
    if value is None or math.isnan(value):
        return "-"
    return f"{value:+.{SHOWN_DECIMALS}f}" if signed else f"{value:.{SHOWN_DECIMALS}f}"


def _perturbations(items: tuple[Perturbation, ...]) -> list[PerturbationRecord]:
    return [PerturbationRecord(node=p.node, effect=p.effect, strength=p.strength) for p in items]


def _objective(goals: tuple[Goal, ...]) -> list[GoalRecord]:
    return [GoalRecord(output=g.output, direction=g.direction) for g in goals]


def _objective_text(goals: tuple[Goal, ...]) -> str:
    return "; ".join(f"{g.direction} {g.output}" for g in goals)


# ---------------------------------------------------------------------------
# Status, cancel, resume
# ---------------------------------------------------------------------------


def _counts(status: ScreenStatus) -> tuple[BaselineCounts, TreatedCounts]:
    return (
        BaselineCounts(done=status.baselines_done, failed=status.baselines_failed, pending=status.baselines_pending),
        TreatedCounts(
            total=status.treated_total,
            done=status.treated_done,
            failed=status.treated_failed,
            pending=status.treated_pending,
            blocked=status.treated_blocked,
        ),
    )


def _status_payload(session_id: str, status: ScreenStatus) -> ScreenStatusResult:
    baselines, treated = _counts(status)
    return ScreenStatusResult(
        server="PROFILE",
        session_id=session_id,
        screen_id=status.screen_id,
        state=status.state,
        patients=status.patients,
        treatments=status.treatments,
        baselines=baselines,
        treated=treated,
        elapsed_seconds=status.elapsed_seconds,
        eta_seconds=status.eta_seconds,
        workers=status.workers,
        attempts=status.attempts,
        failures=[ScreenFailure(**failure) for failure in status.failures],
        failed_total=status.failed_total,
        error=status.error,
        manifest_file=status.manifest_file,
        journal_file=status.journal_file,
    )


def _failure_line(failure: dict) -> str:
    what = "baseline" if failure["treatment"] is None else failure["treatment"]
    return f"FAILED {failure['patient_id']} / {what}: {failure['error']} {failure['diagnostic']}".strip()


def _status_text(status: ScreenStatus) -> str:
    treated = (
        f"Treated simulations: {status.treated_done} done, {status.treated_failed} failed, "
        f"{status.treated_pending} pending"
        + (f", {status.treated_blocked} blocked by a failed baseline" if status.treated_blocked else "")
        + f" of {status.treated_total}."
    )
    lines = [
        f"Treatment screen {status.screen_id}: {status.state}. {status.patients} patient(s) x {status.treatments} treatment(s).",
        f"Untreated baselines: {status.baselines_done} done, {status.baselines_failed} failed, "
        f"{status.baselines_pending} pending of {status.patients}. {treated}",
        f"Elapsed {_duration(status.elapsed_seconds)}"
        + (f", about {_duration(status.eta_seconds)} left." if status.eta_seconds is not None else "."),
    ]
    if status.error:
        lines.append(f"ERROR: {status.error}")
    lines += [_failure_line(failure) for failure in status.failures[:5]]
    if status.failed_total > 5:
        lines.append(f"… {status.failed_total} failed simulations in all (first {len(status.failures)} in the structured result).")
    if status.state == "running":
        lines.append("\nNEXT STEP: call get_screen_status() again later, or cancel_screen() to stop. "
                     "get_screen_results() already ranks what is finished.")
    elif status.state in ("cancelled", "failed") or status.failed_total or status.treated_blocked:
        lines.append("\nNEXT STEP: call resume_screen() to simulate what is missing or failed, or get_screen_results() to read the ranking.")
    else:
        lines.append("\nNEXT STEP: call get_screen_results() to read the ranking.")
    return "\n".join(lines)


@tool(
    title="Get treatment screen status",
    annotations=_READ_ONLY_TOOL,
    structured_output=True,
)
@_session_locked
def get_screen_status(
    screen_id: NonEmptyString | None = Field(
        default=None, description="Screen to report on. Omit for the session's most recent screen."
    ),
    session_id: NonEmptyString | None = Field(
        default=None, description="Session that started the screen. Omit to use the active default session."
    ),
) -> Annotated[CallToolResult, ScreenStatusResult]:
    """Progress of a treatment screen: baselines and treated simulations done, failed and pending, time, failures."""
    sess = ensure_session(session_id)
    status = sess.get_screen(screen_id).status()
    return structured_report(_status_text(status), _status_payload(sess.session_id, status))


@tool(
    title="Cancel a treatment screen",
    annotations=_IDEMPOTENT_TOOL,
    structured_output=True,
)
@_session_locked
def cancel_screen(
    screen_id: NonEmptyString | None = Field(
        default=None, description="Screen to stop. Omit for the session's most recent screen."
    ),
    session_id: NonEmptyString | None = Field(
        default=None, description="Session that started the screen. Omit to use the active default session."
    ),
) -> Annotated[CallToolResult, ScreenStatusResult]:
    """Stop a treatment screen. Simulations already started finish; finished ones are kept and the screen can be resumed."""
    sess = ensure_session(session_id)
    screen = sess.get_screen(screen_id)
    screen.cancel()
    screen.join()
    status = screen.status()
    return structured_report(_status_text(status), _status_payload(sess.session_id, status))


@tool(
    title="Resume a treatment screen",
    annotations=_NON_IDEMPOTENT_TOOL,
    structured_output=True,
)
@_session_locked
def resume_screen(
    screen_id: NonEmptyString | None = Field(
        default=None, description="Screen to resume. Omit for the session's most recent screen."
    ),
    session_id: NonEmptyString | None = Field(
        default=None, description="Session that started the screen. Omit to use the active default session."
    ),
) -> Annotated[CallToolResult, ScreenStatusResult]:
    """Simulate only what a cancelled, failed or partly failed screen is missing, with the same model, profiles and settings.

    The model and profiles are checked by hash against the screen's manifest. Failed simulations are tried again,
    and the treatments of a patient whose baseline failed are simulated once its baseline succeeds.
    """
    sess = ensure_session(session_id)
    screen = sess.get_screen(screen_id)
    others = [job for job in sess.active_runs() if job is not screen]
    if others:
        raise ValueError(f"{others[0].label} {others[0].run_id} is still running in this session; wait for it or cancel it.")
    remaining = screen.resume(sess.require_model(), sess.profiles)
    status = screen.status()
    text = f"Resumed: {remaining} simulation(s) to do.\n" + _status_text(status)
    return structured_report(text, _status_payload(sess.session_id, status))


# ---------------------------------------------------------------------------
# Start
# ---------------------------------------------------------------------------


def to_treatment(item: TreatmentInput) -> Treatment:
    perturbations = tuple(Perturbation(p.node, p.effect, p.strength) for p in item.perturbations)
    return Treatment(item.name or default_name(perturbations), perturbations)


@tool(
    title="Screen treatments on personalized models",
    annotations=_NON_IDEMPOTENT_TOOL,
    structured_output=True,
)
@_session_locked
def screen_treatments(
    objective: Annotated[
        list[GoalInput],
        Field(
            min_length=1,
            max_length=MAX_OUTPUTS,
            description="Outputs to move and in which direction, e.g. Apoptosis: increase and Proliferation: decrease.",
        ),
    ],
    session_id: NonEmptyString | None = Field(
        default=None, description="Session holding the model and profiles. Omit to use the active default session."
    ),
    cohort_run_id: NonEmptyString | None = Field(
        default=None,
        description=(
            "Reuse this cohort run's profiles, rate_factor, reset_inputs_to, patients and simulation settings "
            "(then omit profiles, rate_factor and reset_inputs_to). The screen simulates its own baselines."
        ),
    ),
    profiles: list[NonEmptyString] | None = Field(
        default=None,
        min_length=1,
        max_length=4,
        description="Names of loaded profiles to combine (at most one per kind). Required without cohort_run_id.",
    ),
    treatments: list[TreatmentInput] | None = Field(
        default=None,
        min_length=1,
        max_length=MAX_TREATMENTS,
        description="Explicit treatments. Give this or candidate_nodes.",
    ),
    candidate_nodes: list[NonEmptyString] | None = Field(
        default=None,
        min_length=1,
        description=(
            "Generate treatments from these nodes: one per node (mode 'single'), or one per pair of them "
            f"(mode 'pairs', at most {MAX_PAIR_CANDIDATES} nodes = 190 pairs). Give this or treatments."
        ),
    ),
    mode: Literal["single", "pairs"] = Field(default="single", description="With candidate_nodes: 'single' or 'pairs'."),
    effect: EFFECT = Field(default="inhibit", description="With candidate_nodes: 'inhibit' (lock OFF) or 'activate' (lock ON)."),
    patients: list[NonEmptyString] | None = Field(
        default=None,
        max_length=MAX_PATIENT_IDS,
        description="Only these patients (each in every profile, and in the cohort run if one is given). Omit for all.",
    ),
    first_n: int | None = Field(default=None, ge=1, description="Only the first N patients, in profile order."),
    rate_factor: float | None = Field(
        default=None, gt=1, description="Required with a rates_basic or rates_advanced profile (the papers use 100)."
    ),
    reset_inputs_to: float | None = Field(
        default=None, ge=0, le=1,
        description="Input nodes start at this probability and constants at their value (0.5 in the original PROFILE).",
    ),
    sample_count: int | None = Field(default=None, ge=1, description="Override sample_count (the cohort run's, else the .cfg)."),
    max_time: float | None = Field(default=None, gt=0, description="Override max_time."),
    time_tick: float | None = Field(default=None, gt=0, description="Override time_tick."),
    seed: int | None = Field(default=None, ge=0, description="Random seed, the same for every simulation."),
    workers: int | None = Field(
        default=None, ge=1, description="Simulations run in parallel (default: min(4, CPUs); at most the CPU count)."
    ),
    confirm_large_run: bool = Field(
        default=False,
        description="Accept a screen whose estimated cost is above the guard threshold (the refusal gives the estimate).",
    ),
) -> Annotated[CallToolResult, ScreenStartResult]:
    """Start a background screen: simulate candidate treatments on personalized patient models and rank them.

    For each patient the untreated personalized model is simulated first (the baseline), then every
    treated one; a treatment locks its nodes OFF (inhibit) or ON (activate) and overrides the patient's
    profile on them. All simulations share one seed. The result per patient and treatment is the final
    probability of each objective output, its change from the baseline, and a score: the mean of those
    changes, each multiplied by +1 for 'increase' or -1 for 'decrease' (higher is better). Returns at
    once with a screen_id; follow it with get_screen_status and read it with get_screen_results.
    The number of simulations is patients x (treatments + 1) and is checked against the cost guard.
    Only full inhibition or activation is supported. Results are model predictions.
    """
    sess = ensure_session(session_id)
    model = sess.require_model()
    if (treatments is None) == (candidate_nodes is None):
        raise ValueError("Give either treatments (an explicit list) or candidate_nodes (with mode and effect), not both.")

    if cohort_run_id is not None:
        if profiles is not None or rate_factor is not None or reset_inputs_to is not None:
            raise ValueError(
                "With cohort_run_id the screen reuses that run's profiles, rate_factor and reset_inputs_to: omit them."
            )
        run = sess.get_run(cohort_run_id)
        chosen = list(run.plan.profiles)
        rate_factor, reset_inputs_to = run.plan.rate_factor, run.plan.reset_inputs_to
        in_run = list(run.plan.patients)
        if patients is not None:
            outside = [p for p in dict.fromkeys(patients) if p not in set(in_run)]
            if outside:
                raise ValueError(f"Patient(s) not in cohort run {run.run_id}: {', '.join(outside[:10])}.")
        elif first_n is not None:
            patients, first_n = in_run[:first_n], None
        else:
            patients = in_run
        base = run.plan.settings
        sample_count = base.sample_count if sample_count is None else sample_count
        max_time = base.max_time if max_time is None else max_time
        time_tick = base.time_tick if time_tick is None else time_tick
        seed = base.seed if seed is None else seed
        source = run.run_id
    else:
        if profiles is None:
            raise ValueError("Give profiles (names of loaded profiles) or cohort_run_id (a cohort run to reuse).")
        chosen = [sess.get_profile(name) for name in dict.fromkeys(profiles)]
        source = None

    goals = [Goal(g.output, g.direction) for g in objective]
    listed = None if treatments is None else [to_treatment(t) for t in treatments]
    plan, report = plan_screen(
        model,
        chosen,
        goals,
        treatments=listed,
        candidate_nodes=candidate_nodes,
        mode=mode,
        effect=effect,
        rate_factor=rate_factor,
        reset_inputs_to=reset_inputs_to,
        patients=patients,
        first_n=first_n,
        sample_count=sample_count,
        max_time=max_time,
        time_tick=time_tick,
        seed=seed,
        workers=workers,
        source_cohort_run_id=source,
    )
    cost = report.cost
    if cost.over_threshold and not confirm_large_run:
        raise ValueError(
            f"This screen would simulate {cost.runs} models ({len(plan.patients)} patients x "
            f"({len(plan.treatments)} treatments + 1 baseline)) of {cost.node_count} nodes, {cost.sample_count} samples "
            f"and {cost.ticks:g} time steps each: estimated cost {cost.units:.2e}, above the limit {cost.threshold:.1e} "
            f"(roughly {cost.cpu_seconds / 60:.1f} CPU-minutes on the development machine, "
            f"{cost.cpu_seconds / 60 / plan.workers:.1f} minutes with {plan.workers} workers). "
            "Reduce patients (first_n, patients), treatments, sample_count or max_time, or pass confirm_large_run=true."
        )
    directory = get_artifact_dir(_SERVER_ROOT, sess.session_id)
    screen = ScreenRun(new_run_id(), sess.session_id, model, plan, directory)
    sess.add_screen(screen)
    screen.start()

    settings = plan.settings
    payload = ScreenStartResult(
        server="PROFILE",
        session_id=sess.session_id,
        screen_id=screen.run_id,
        state="running",
        model_revision=model.revision,
        source_cohort_run_id=source,
        profiles=[ProfileRef(name=p.name, kind=p.kind, profile_hash=p.content_hash) for p in chosen],
        rate_factor=rate_factor,
        reset_inputs_to=reset_inputs_to,
        objective=_objective(plan.goals),
        patient_count=len(plan.patients),
        treatment_count=len(plan.treatments),
        treatments=[TreatmentRecord(name=t.name, perturbations=_perturbations(t.perturbations)) for t in plan.treatments[:100]],
        excluded_patients=NameList.of(report.excluded_patients),
        patients_without_values=NameList.of(report.patients_without_values),
        settings=CohortSettingsSummary(
            sample_count=settings.sample_count,
            max_time=settings.max_time,
            time_tick=settings.time_tick,
            seed=settings.seed,
            thread_count=settings.thread_count,
            workers=plan.workers,
        ),
        cost=CohortCostSummary(
            runs=cost.runs,
            node_count=cost.node_count,
            sample_count=cost.sample_count,
            ticks=cost.ticks,
            cost_units=cost.units,
            threshold_units=cost.threshold,
            estimated_cpu_seconds=cost.cpu_seconds,
        ),
        manifest_file=str(screen.manifest_path),
        journal_file=str(screen.journal_path),
        warnings=report.warnings,
    )
    lines = [
        f"Treatment screen {screen.run_id} started in the background: {len(plan.patients)} patient(s) x "
        f"{len(plan.treatments)} treatment(s), each patient's untreated baseline first, on {plan.workers} worker(s). "
        f"Objective: {_objective_text(plan.goals)}.",
        f"Settings (same for every simulation): sample_count={settings.sample_count}, max_time={settings.max_time:g}, "
        f"time_tick={settings.time_tick:g}, seed={settings.seed}.",
        f"{cost.runs} simulations, estimated cost {cost.units:.2e} (limit {cost.threshold:.1e}), roughly "
        f"{cost.cpu_seconds:.0f} CPU-seconds.",
        *(f"WARNING: {message}" for message in report.warnings),
        INTERPRETATION_GUARD,
        "\nNEXT STEP: call get_screen_status() to follow the screen.",
    ]
    return structured_report("\n".join(lines), payload)


# ---------------------------------------------------------------------------
# Results
# ---------------------------------------------------------------------------


def _ranking_row(row: R.TreatmentStats) -> TreatmentRanking:
    return TreatmentRanking(
        rank=row.rank,
        treatment=row.name,
        perturbations=_perturbations(row.perturbations),
        n=row.n,
        failed=row.failed,
        pending=row.pending,
        blocked=row.blocked,
        mean_score=_num(row.mean_score),
        median_score=_num(row.median_score),
        fraction_improved=_num(row.fraction_improved),
        mean_delta={o: _num(v) for o, v in row.mean_delta.items()},
        mean_outputs={o: _num(v) for o, v in row.mean_outputs.items()},
    )


def _pair_row(row: R.PairResult) -> PatientTreatmentRow:
    return PatientTreatmentRow(
        rank=row.rank,
        treatment=row.name,
        perturbations=_perturbations(row.perturbations),
        status=row.status,
        outputs=row.outputs,
        delta=row.delta,
        score=_num(row.score),
        error=row.error,
    )


def _ranking_line(row: R.TreatmentStats, outputs: list[str]) -> str:
    if not row.n:
        return f"- {row.name}: no result yet ({row.failed} failed, {row.pending} pending, {row.blocked} blocked)"
    deltas = ", ".join(f"{o} {_fmt(row.mean_delta[o], signed=True)}" for o in outputs)
    return (
        f"{row.rank}. {row.name}: mean score {_fmt(row.mean_score, signed=True)} (median {_fmt(row.median_score, signed=True)}), "
        f"improves {row.fraction_improved:.0%} of {row.n} patient(s); mean change: {deltas}"
        + (f" [{row.failed} failed, {row.pending} pending, {row.blocked} blocked]" if row.failed or row.pending or row.blocked else "")
    )


def _pair_line(row: R.PairResult, outputs: list[str]) -> str:
    if row.status != "ok":
        return f"- {row.name}: {row.status}" + (f" ({row.error})" if row.error else "")
    deltas = ", ".join(f"{o} {_fmt(row.outputs[o])} ({_fmt(row.delta[o], signed=True)})" for o in outputs)
    return f"{row.rank}. {row.name}: score {_fmt(row.score, signed=True)}; {deltas}"


@tool(
    title="Get treatment screen results",
    annotations=_READ_ONLY_TOOL,
    structured_output=True,
)
@_session_locked
def get_screen_results(
    screen_id: NonEmptyString | None = Field(
        default=None, description="Screen to read. Omit for the session's most recent screen."
    ),
    session_id: NonEmptyString | None = Field(
        default=None, description="Session that started the screen. Omit to use the active default session."
    ),
    view: SCREEN_VIEW = Field(
        default="cohort",
        description="'cohort': treatments ranked across the patients; 'patient': every treatment ranked for one patient.",
    ),
    patient_id: NonEmptyString | None = Field(default=None, description="Patient to rank treatments for (view 'patient')."),
    min_effect: float = Field(
        default=0.0,
        ge=0,
        description="A patient counts as improved when the score is above this (default 0). Use the reported noise_floor to ignore noise.",
    ),
    offset: int = Field(default=0, ge=0, description="First row of the page."),
    limit: int = Field(default=25, ge=1, le=MAX_PAGE, description="Rows per page, at most 100."),
) -> Annotated[CallToolResult, ScreenResultsResult]:
    """Rank the screened treatments, from what is finished: across the cohort, or for one patient.

    Per (patient, treatment): the final probability of each objective output, its change from the patient's
    untreated model, and the score, the mean of the changes signed by the objective (higher is better).
    The cohort view gives per treatment the mean and median score, the fraction of patients improved and the
    mean change per output; the patient view lists every treatment for that patient. Pending, blocked and
    failed simulations enter no statistic. Results are model predictions.
    """
    sess = ensure_session(session_id)
    screen = sess.get_screen(screen_id)
    results = R.load_screen_results(screen)
    plan = screen.plan
    floor = R.noise_floor(plan.settings.sample_count)
    found = results.baseline_counts()
    baselines = BaselineCounts(done=found["ok"], failed=found["failed"], pending=found["pending"])
    counts = results.treated_counts()
    treated = TreatedCounts(
        total=len(results.patients) * len(results.treatments),
        done=counts["ok"], failed=counts["failed"], pending=counts["pending"], blocked=counts["blocked"],
    )
    baseline_mean = {o: _num(v) for o, v in results.baseline_mean().items()}
    notes = []
    if results.state == "running" or counts["pending"] or counts["blocked"]:
        notes.append("Partial: some simulations have no result yet (pending), or are blocked by a failed baseline.")
    notes.append(
        f"Changes below about {floor:.3f} may be sampling noise (a conservative bound for sample_count "
        f"{plan.settings.sample_count}); be cautious ranking treatments closer than that."
    )
    notes.append(INTERPRETATION_GUARD)

    ranking: list[TreatmentRanking] = []
    pairs: list[PatientTreatmentRow] = []
    baseline_of_patient = status_of_patient = None
    shown_patient = None
    header = (
        f"Treatment screen {screen.run_id} ({results.state}): objective {_objective_text(plan.goals)}. "
        f"{len(results.patients)} patient(s), {len(results.treatments)} treatment(s). "
        f"Baselines {baselines.done} ok / {baselines.failed} failed / {baselines.pending} pending; treated "
        f"{treated.done} ok / {treated.failed} failed / {treated.pending} pending / {treated.blocked} blocked."
    )
    lines = [header]
    if view == "patient":
        if patient_id is None:
            raise ValueError("view='patient' needs patient_id.")
        if patient_id not in results.patients:
            raise ValueError(f"Patient {patient_id!r} is not in this screen (first patients: {', '.join(results.patients[:10])}).")
        shown_patient = patient_id
        baseline_of_patient, status_of_patient, rows = results.patient_ranking(patient_id)
        total = len(rows)
        page = rows[offset : offset + limit]
        pairs = [_pair_row(r) for r in page]
        lines.append(
            f"Patient {patient_id!r}: untreated baseline ({status_of_patient}) "
            + ", ".join(f"{o} {_fmt(v)}" for o, v in baseline_of_patient.items())
            + ". Higher score is better."
        )
        lines += [_pair_line(r, results.outputs) for r in page]
        if status_of_patient == "failed":
            lines.append(f"The baseline failed: {results.baseline_errors.get(results.patients.index(patient_id), '')}".strip())
    else:
        rows = results.ranking(min_effect)
        total = len(rows)
        page = rows[offset : offset + limit]
        ranking = [_ranking_row(r) for r in page]
        lines.append(
            "Mean untreated probability: " + ", ".join(f"{o} {_fmt(v)}" for o, v in baseline_mean.items())
            + f". Treatments ranked by mean score (higher is better); 'improves' counts scores above {min_effect:g}."
        )
        lines += [_ranking_line(r, results.outputs) for r in page]
    if offset + len(page) < total:
        lines.append(f"\nMore rows: call again with offset={offset + len(page)}.")
    lines += [f"NOTE: {note}" for note in notes]
    if view == "cohort" and ranking and ranking[0].rank == 1 and len(results.patients) > 1:
        lines.append("\nNEXT STEP: call get_screen_results(view='patient', patient_id=...) to see one patient's ranking.")
    payload = ScreenResultsResult(
        server="PROFILE",
        session_id=sess.session_id,
        screen_id=screen.run_id,
        state=results.state,
        view=view,
        objective=_objective(plan.goals),
        outputs=results.outputs,
        patients=len(results.patients),
        treatments=len(results.treatments),
        baselines=baselines,
        treated=treated,
        baseline_mean=baseline_mean,
        ranking=ranking,
        patient_id=shown_patient,
        patient_baseline_status=status_of_patient,
        patient_baseline=baseline_of_patient,
        pairs=pairs,
        offset=offset,
        limit=limit,
        total_rows=total,
        min_effect=min_effect,
        noise_floor=floor,
        notes=notes,
    )
    return structured_report("\n".join(lines), payload)
