"""Cohort run tools (spec 04): start, status, cancel and resume a background run."""
from __future__ import annotations

from pathlib import Path
from typing import Annotated

from mcp.types import CallToolResult
from pydantic import Field

from mcp_biomodelling_servers.artifact_manager import get_artifact_dir
from mcp_biomodelling_servers.structured_outputs import structured_report

from ..app import tool
from ..contracts import IDEMPOTENT as _IDEMPOTENT_TOOL
from ..contracts import NON_IDEMPOTENT as _NON_IDEMPOTENT_TOOL
from ..contracts import READ_ONLY as _READ_ONLY_TOOL
from ..contracts import NonEmptyString
from ..locking import session_locked as _session_locked
from ..outputs import (
    CohortCostSummary,
    CohortFailure,
    CohortSettingsSummary,
    CohortStartResult,
    CohortStatusResult,
    NameList,
    ProfileRef,
)
from ..services.cohort import (
    MAX_KEPT_TRAJECTORIES,
    MAX_OUTPUTS,
    CohortRun,
    RunStatus,
    new_run_id,
    plan_cohort,
)
from ..session_manager import ensure_session

_SERVER_ROOT = Path(__file__).parent.parent
MAX_PATIENT_IDS = 5000


def _duration(seconds: float | None) -> str:
    if seconds is None:
        return "unknown"
    minutes, secs = divmod(int(seconds), 60)
    return f"{minutes} min {secs} s" if minutes else f"{secs} s"


def _status_payload(session_id: str, status: RunStatus) -> CohortStatusResult:
    return CohortStatusResult(
        server="PROFILE",
        session_id=session_id,
        cohort_run_id=status.cohort_run_id,
        state=status.state,
        wt_status=status.wt_status,
        total=status.total,
        done=status.done,
        failed=status.failed,
        pending=status.pending,
        elapsed_seconds=status.elapsed_seconds,
        eta_seconds=status.eta_seconds,
        workers=status.workers,
        attempts=status.attempts,
        failures=[CohortFailure(**failure) for failure in status.failures],
        failed_total=status.failed,
        patients_with_skipped_values=status.patients_with_skipped_values,
        error=status.error,
        manifest_file=status.manifest_file,
        journal_file=status.journal_file,
    )


def _status_text(status: RunStatus) -> str:
    lines = [
        f"Cohort run {status.cohort_run_id}: {status.state}. WT reference: {status.wt_status}. "
        f"Patients: {status.done} done, {status.failed} failed, {status.pending} pending of {status.total}. "
        f"Elapsed {_duration(status.elapsed_seconds)}"
        + (f", about {_duration(status.eta_seconds)} left." if status.eta_seconds is not None else "."),
    ]
    if status.error:
        lines.append(f"ERROR: {status.error}")
    for failure in status.failures[:5]:
        lines.append(f"FAILED {failure['patient_id']}: {failure['error']} {failure['diagnostic']}".strip())
    if status.failed > 5:
        lines.append(f"… {status.failed} failed patients in all (first {len(status.failures)} in the structured result).")
    if status.patients_with_skipped_values:
        lines.append(
            f"NOTE: {status.patients_with_skipped_values} patient(s) had profile values that could not be "
            "applied (see preview_personalization)."
        )
    if status.state == "running":
        lines.append("\nNEXT STEP: call get_cohort_status() again later, or cancel_cohort_run() to stop.")
    elif status.state in ("cancelled", "failed") or status.failed:
        lines.append("\nNEXT STEP: call resume_cohort_run() to simulate what is missing or failed.")
    return "\n".join(lines)


@tool(
    title="Run a patient cohort",
    annotations=_NON_IDEMPOTENT_TOOL,
    structured_output=True,
)
@_session_locked
def run_cohort(
    profiles: Annotated[
        list[NonEmptyString],
        Field(min_length=1, max_length=4, description="Names of loaded profiles to combine: at most one per kind."),
    ],
    outputs: Annotated[
        list[NonEmptyString],
        Field(
            min_length=1,
            max_length=MAX_OUTPUTS,
            description="Output nodes to report (1-10): the engine tracks every combination of their states.",
        ),
    ],
    session_id: NonEmptyString | None = Field(
        default=None, description="Session holding the model and profiles. Omit to use the active default session."
    ),
    rate_factor: float | None = Field(
        default=None, gt=1, description="Required with a rates_basic or rates_advanced profile (the papers use 100)."
    ),
    reset_inputs_to: float | None = Field(
        default=None,
        ge=0,
        le=1,
        description="Reproduce the original preparation: input nodes start at this probability (0.5 in the "
        "original) and constants at their value. Applies to WT too. Omit to keep the .cfg initial states.",
    ),
    patients: list[NonEmptyString] | None = Field(
        default=None,
        max_length=MAX_PATIENT_IDS,
        description="Only these patients (each must be in every selected profile). Omit for all common patients.",
    ),
    first_n: int | None = Field(default=None, ge=1, description="Only the first N common patients, in profile order."),
    keep_trajectories: list[NonEmptyString] | None = Field(
        default=None,
        max_length=MAX_KEPT_TRAJECTORIES,
        description="Patients whose output trajectories over time are saved (at most 20). The WT trajectory is always saved.",
    ),
    keep_states: bool = Field(
        default=False,
        description=(
            "Also store, for every simulation, the probability of each combination of output states "
            "(e.g. 'Apoptosis -- Proliferation'), for the optional state table of export_cohort_results. "
            "Larger files: up to 2^outputs states per patient."
        ),
    ),
    sample_count: int | None = Field(default=None, ge=1, description="Override the .cfg sample_count (trajectories per simulation)."),
    max_time: float | None = Field(default=None, gt=0, description="Override the .cfg max_time."),
    time_tick: float | None = Field(default=None, gt=0, description="Override the .cfg time_tick."),
    seed: int | None = Field(default=None, ge=0, description="Random seed, the same for WT and every patient. Default: the .cfg seed, or 0."),
    workers: int | None = Field(
        default=None, ge=1, description="Simulations run in parallel (default: min(4, CPUs); at most the CPU count)."
    ),
    confirm_large_run: bool = Field(
        default=False,
        description="Accept a run whose estimated cost is above the guard threshold (the refusal gives the estimate).",
    ),
) -> Annotated[CallToolResult, CohortStartResult]:
    """Start a background cohort run: a WT reference first, then one personalized simulation per patient.

    Returns at once with a cohort_run_id; follow it with get_cohort_status. Every patient (and WT)
    uses the same settings and seed, so differences come from the profiles. Results are saved as
    they are ready, so a cancelled or partly failed run can be resumed. A patient whose simulation
    fails is recorded and does not stop the others. Only patients present in every selected profile
    are simulated; the others are listed. Output nodes are required.
    """
    sess = ensure_session(session_id)
    model = sess.require_model()
    chosen = [sess.get_profile(name) for name in dict.fromkeys(profiles)]
    plan, report = plan_cohort(
        model,
        chosen,
        list(outputs),
        rate_factor=rate_factor,
        reset_inputs_to=reset_inputs_to,
        patients=patients,
        first_n=first_n,
        keep_trajectories=keep_trajectories,
        sample_count=sample_count,
        max_time=max_time,
        time_tick=time_tick,
        seed=seed,
        workers=workers,
        keep_states=keep_states,
    )
    cost = report.cost
    if cost.over_threshold and not confirm_large_run:
        raise ValueError(
            f"This run would simulate {cost.runs} models (patients plus WT) of {cost.node_count} nodes, "
            f"{cost.sample_count} samples and {cost.ticks:g} time steps each: estimated cost "
            f"{cost.units:.2e}, above the limit {cost.threshold:.1e} (roughly {cost.cpu_seconds / 60:.1f} CPU-minutes "
            f"on the development machine, {cost.cpu_seconds / 60 / plan.workers:.1f} minutes with {plan.workers} workers). "
            "Reduce patients (first_n, patients), sample_count or max_time, or pass confirm_large_run=true."
        )
    directory = get_artifact_dir(_SERVER_ROOT, sess.session_id)
    run = CohortRun(new_run_id(), sess.session_id, model, plan, directory)
    sess.add_run(run)
    run.start()

    settings = plan.settings
    payload = CohortStartResult(
        server="PROFILE",
        session_id=sess.session_id,
        cohort_run_id=run.run_id,
        state="running",
        model_revision=model.revision,
        profiles=[ProfileRef(name=p.name, kind=p.kind, profile_hash=p.content_hash) for p in chosen],
        rate_factor=rate_factor,
        reset_inputs_to=reset_inputs_to,
        outputs=list(plan.outputs),
        patient_count=len(plan.patients),
        excluded_patients=NameList.of(report.excluded_patients),
        patients_without_values=NameList.of(report.patients_without_values),
        trajectories_kept=list(plan.keep_trajectories),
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
        manifest_file=str(run.manifest_path),
        journal_file=str(run.journal_path),
        warnings=report.warnings,
    )
    lines = [
        f"Cohort run {run.run_id} started in the background: WT reference, then {len(plan.patients)} patient(s) "
        f"on {plan.workers} worker(s). Outputs: {', '.join(plan.outputs)}.",
        f"Settings (same for every simulation): sample_count={settings.sample_count}, max_time={settings.max_time:g}, "
        f"time_tick={settings.time_tick:g}, seed={settings.seed}.",
        f"Estimated cost {cost.units:.2e} (limit {cost.threshold:.1e}), roughly {cost.cpu_seconds:.0f} CPU-seconds.",
        *(f"WARNING: {message}" for message in report.warnings),
        "\nNEXT STEP: call get_cohort_status() to follow the run.",
    ]
    return structured_report("\n".join(lines), payload)


@tool(
    title="Get cohort run status",
    annotations=_READ_ONLY_TOOL,
    structured_output=True,
)
@_session_locked
def get_cohort_status(
    cohort_run_id: NonEmptyString | None = Field(
        default=None, description="Run to report on. Omit for the session's most recent run."
    ),
    session_id: NonEmptyString | None = Field(
        default=None, description="Session that started the run. Omit to use the active default session."
    ),
) -> Annotated[CallToolResult, CohortStatusResult]:
    """Progress of a cohort run: patients done, failed and pending, time elapsed and left, and failures."""
    sess = ensure_session(session_id)
    status = sess.get_run(cohort_run_id).status()
    return structured_report(_status_text(status), _status_payload(sess.session_id, status))


@tool(
    title="Cancel a cohort run",
    annotations=_IDEMPOTENT_TOOL,
    structured_output=True,
)
@_session_locked
def cancel_cohort_run(
    cohort_run_id: NonEmptyString | None = Field(
        default=None, description="Run to stop. Omit for the session's most recent run."
    ),
    session_id: NonEmptyString | None = Field(
        default=None, description="Session that started the run. Omit to use the active default session."
    ),
) -> Annotated[CallToolResult, CohortStatusResult]:
    """Stop a cohort run. Simulations already started finish; finished patients are kept and the run can be resumed."""
    sess = ensure_session(session_id)
    run = sess.get_run(cohort_run_id)
    run.cancel()
    run.join()
    status = run.status()
    return structured_report(_status_text(status), _status_payload(sess.session_id, status))


@tool(
    title="Resume a cohort run",
    annotations=_NON_IDEMPOTENT_TOOL,
    structured_output=True,
)
@_session_locked
def resume_cohort_run(
    cohort_run_id: NonEmptyString | None = Field(
        default=None, description="Run to resume. Omit for the session's most recent run."
    ),
    session_id: NonEmptyString | None = Field(
        default=None, description="Session that started the run. Omit to use the active default session."
    ),
) -> Annotated[CallToolResult, CohortStatusResult]:
    """Simulate only what a cancelled, failed or partly failed run is missing, with the same model, profiles and settings.

    The model and profiles are checked by hash against the run's manifest. Failed patients are tried again.
    """
    sess = ensure_session(session_id)
    run = sess.get_run(cohort_run_id)
    others = [r for r in sess.active_runs() if r is not run]
    if others:
        raise ValueError(f"Cohort run {others[0].run_id} is still running in this session; wait for it or cancel it.")
    remaining = run.resume(sess.require_model(), sess.profiles)
    status = run.status()
    text = f"Resumed: {remaining} simulation(s) to do.\n" + _status_text(status)
    return structured_report(text, _status_payload(sess.session_id, status))
