"""Cohort runs: one simulation per patient plus a WT reference (spec 04).

A run works in a background thread. Its patients are simulated by a pool of
worker threads; each simulation is one call to ``Simulation.run``, which the
MaBoSS server's engine patch executes in an isolated child process, so the pool
needs no further process isolation and a crashing engine cannot take the server
down. Every result is appended to a journal file as soon as it is ready, which
is what makes a run resumable.

Files of a run (flat, inside the session's artifact directory):

* ``cohort_<id>_manifest.json``: what was run (reproducibility), rewritten
  atomically on every state change;
* ``cohort_<id>_results.jsonl``: one JSON record per finished simulation, in
  completion order, each carrying its patient index (the last record of a
  patient wins, so a retry supersedes a failure);
* ``cohort_<id>_trajectory_<index>.csv`` / ``..._wt.csv``: output trajectories
  of the WT run and of the patients the agent asked to keep.
"""
from __future__ import annotations

import json
import logging
import os
import shutil
import threading
import time
import uuid
from collections import deque
from concurrent.futures import FIRST_COMPLETED, Future, ThreadPoolExecutor, wait
from dataclasses import dataclass, field
from importlib import metadata
from pathlib import Path

from mcp_biomodelling_servers.artifact_manager import safe_artifact_path
from mcp_biomodelling_servers.timestamps import utc_now

from .model import LoadedModel
from .personalize import Personalization, apply_changes, personalize
from .profiles import Profile, patient_intersection

logger = logging.getLogger(__name__)

MAX_OUTPUTS = 10
MAX_KEPT_TRAJECTORIES = 20
MAX_REPORTED_FAILURES = 20
# Cost guard (decision 5). Cost = runs x sample_count x (max_time / time_tick) x nodes.
# Calibrated on Fumia2013 (98 nodes, sample_count 1000, max_time 20, time_tick 0.01) x 100
# patients, which took about 63 CPU-seconds (0.63 s per patient, 4 patients timed) with the
# bundled cmaboss engine on an Apple-silicon laptop: 1.96e10 units, i.e. ~3.1e8 units/CPU-second.
COST_THRESHOLD = 2.0e10
UNITS_PER_CPU_SECOND = 3.0e8
MAX_DIAGNOSTIC_CHARS = 1000
RESERVED_ID = "WT"

ACTIVE_STATES = ("running",)
RESUMABLE_STATES = ("cancelled", "failed", "completed")


# ---------------------------------------------------------------------------
# Planning
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class CohortSettings:
    """Simulation settings shared by the WT run and every patient (decision 4)."""

    sample_count: int
    max_time: float
    time_tick: float
    seed: int
    thread_count: int = 1  # forced inside the pool to avoid oversubscription


@dataclass(frozen=True)
class CohortPlan:
    profiles: tuple[Profile, ...]
    outputs: tuple[str, ...]
    rate_factor: float | None
    reset_inputs_to: float | None
    settings: CohortSettings
    patients: tuple[str, ...]  # in the first profile's order
    keep_trajectories: tuple[str, ...]
    workers: int
    keep_states: bool = False  # also store the probability of each combination of outputs


@dataclass(frozen=True)
class Cost:
    runs: int
    node_count: int
    sample_count: int
    ticks: float
    units: float
    threshold: float = COST_THRESHOLD

    @property
    def cpu_seconds(self) -> float:
        return self.units / UNITS_PER_CPU_SECOND

    @property
    def over_threshold(self) -> bool:
        return self.units > self.threshold


@dataclass
class PlanReport:
    cost: Cost
    excluded_patients: list[str]  # in some profile but not in all of those combined
    patients_without_values: list[str]  # zero coverage: identical to WT
    warnings: list[str] = field(default_factory=list)


def default_workers() -> int:
    return max(1, min(4, os.cpu_count() or 1))


def resolve_settings(
    model: LoadedModel,
    *,
    sample_count: int | None = None,
    max_time: float | None = None,
    time_tick: float | None = None,
    seed: int | None = None,
) -> CohortSettings:
    """Overrides, else the ``.cfg`` values; the seed is the ``.cfg`` seed or 0."""
    cfg = model.settings
    settings = CohortSettings(
        sample_count=int(sample_count if sample_count is not None else cfg.get("sample_count", 1000)),
        max_time=float(max_time if max_time is not None else cfg.get("max_time", 5.0)),
        time_tick=float(time_tick if time_tick is not None else cfg.get("time_tick", 0.1)),
        seed=int(seed if seed is not None else cfg.get("seed_pseudorandom", 0)),
    )
    if settings.sample_count < 1:
        raise ValueError("sample_count must be at least 1.")
    if settings.max_time <= 0 or settings.time_tick <= 0:
        raise ValueError("max_time and time_tick must be positive.")
    if settings.time_tick > settings.max_time:
        raise ValueError(f"time_tick ({settings.time_tick:g}) cannot exceed max_time ({settings.max_time:g}).")
    if settings.seed < 0:
        raise ValueError("seed must be 0 or greater.")
    return settings


def estimate_cost(runs: int, settings: CohortSettings, node_count: int) -> Cost:
    ticks = settings.max_time / settings.time_tick
    return Cost(
        runs, node_count, settings.sample_count, ticks,
        runs * settings.sample_count * ticks * node_count, threshold=COST_THRESHOLD,
    )


def plan_cohort(
    model: LoadedModel,
    profiles: list[Profile],
    outputs: list[str],
    *,
    rate_factor: float | None = None,
    reset_inputs_to: float | None = None,
    patients: list[str] | None = None,
    first_n: int | None = None,
    keep_trajectories: list[str] | None = None,
    sample_count: int | None = None,
    max_time: float | None = None,
    time_tick: float | None = None,
    seed: int | None = None,
    workers: int | None = None,
    keep_states: bool = False,
) -> tuple[CohortPlan, PlanReport]:
    """Validate a run request and return the plan with its cost. Starts nothing."""
    if not profiles:
        raise ValueError("A cohort run needs at least one profile (see load_profile).")
    if not 1 <= len(outputs) <= MAX_OUTPUTS:
        raise ValueError(
            f"Choose between 1 and {MAX_OUTPUTS} output nodes (got {len(outputs)}); the engine "
            "tracks every combination of output states, which grows exponentially. "
            f"Suggested outputs: {', '.join(model.dead_ends[:MAX_OUTPUTS]) or 'none (no dead-end node)'}."
        )
    if len(set(outputs)) != len(outputs):
        raise ValueError("Output nodes must be distinct.")
    unknown = [name for name in outputs if name not in model.nodes]
    if unknown:
        raise ValueError(f"Unknown output node(s): {', '.join(unknown)}. Page through nodes with inspect_model().")
    if patients is not None and first_n is not None:
        raise ValueError("Give either patients or first_n, not both.")
    if first_n is not None and first_n < 1:
        raise ValueError("first_n must be at least 1.")
    cpus = os.cpu_count() or 1
    pool = default_workers() if workers is None else workers
    if not 1 <= pool <= cpus:
        raise ValueError(f"workers must be between 1 and the number of CPUs ({cpus}).")

    common, excluded = patient_intersection(profiles)
    if not common:
        raise ValueError(
            "No patient is present in every selected profile, so there is nothing to simulate "
            "(see list_profiles for the overlap)."
        )
    if patients is not None:
        missing = [p for p in dict.fromkeys(patients) if p not in set(common)]
        if missing:
            raise ValueError(
                f"Patient(s) not present in every selected profile: {', '.join(missing[:10])}"
                + (" …" if len(missing) > 10 else "") + "."
            )
        wanted = set(patients)
        selected = [p for p in common if p in wanted]
    elif first_n is not None:
        selected = common[:first_n]
    else:
        selected = common
    if RESERVED_ID in selected:
        raise ValueError(
            f"{RESERVED_ID!r} is reserved for the reference simulation in result tables. Rename that patient "
            "in the profile(s), or leave it out with patients=[...]."
        )
    kept = list(dict.fromkeys(keep_trajectories or []))
    if len(kept) > MAX_KEPT_TRAJECTORIES:
        raise ValueError(f"Trajectories can be kept for at most {MAX_KEPT_TRAJECTORIES} patients.")
    outside = [p for p in kept if p not in set(selected)]
    if outside:
        raise ValueError(f"keep_trajectories names patient(s) not in this run: {', '.join(outside)}.")

    settings = resolve_settings(model, sample_count=sample_count, max_time=max_time, time_tick=time_tick, seed=seed)
    # Fails early on bad rate_factor / reset_inputs_to, and tells what the first patient gets.
    probe = personalize(model, selected[0], profiles, rate_factor=rate_factor, reset_inputs_to=reset_inputs_to)

    excluded_ids = sorted({p for patients_ in excluded.values() for p in patients_})
    coverage_by_patient = _zero_coverage(profiles, selected)
    plan = CohortPlan(
        profiles=tuple(profiles),
        outputs=tuple(outputs),
        rate_factor=rate_factor,
        reset_inputs_to=reset_inputs_to,
        settings=settings,
        patients=tuple(selected),
        keep_trajectories=tuple(kept),
        workers=pool,
        keep_states=keep_states,
    )
    report = PlanReport(
        cost=estimate_cost(len(selected) + 1, settings, len(model.nodes)),
        excluded_patients=excluded_ids,
        patients_without_values=coverage_by_patient,
        warnings=_plan_warnings(model, plan, probe, excluded_ids, coverage_by_patient),
    )
    return plan, report


def _zero_coverage(profiles: list[Profile], selected: list[str]) -> list[str]:
    """Patients none of whose profiles holds a value that changes the model."""
    chosen = set(selected)
    zero: set[str] | None = None
    for profile in profiles:
        empty = {p for p in profile.zero_coverage_patients if p in chosen}
        zero = empty if zero is None else zero & empty
    return [p for p in selected if p in (zero or set())]


def _plan_warnings(
    model: LoadedModel, plan: CohortPlan, probe: Personalization, excluded: list[str], zero: list[str]
) -> list[str]:
    warnings = []
    if excluded:
        warnings.append(
            f"{len(excluded)} patient(s) are in some selected profile but not in all of them and are "
            "left out (see excluded_patients)."
        )
    if zero:
        warnings.append(
            f"{len(zero)} patient(s) have no value that changes the model and will give the same "
            "result as WT (up to simulation noise)."
        )
    not_outputs = [o for o in plan.outputs if model.nodes[o].kind != "regulated"]
    if not_outputs:
        warnings.append(
            f"Output node(s) {', '.join(not_outputs)} are input or constant nodes: their value is set "
            "by the model, not computed."
        )
    if probe.skipped:
        warnings.append(
            f"For the first patient, {len(probe.skipped)} profile value(s) cannot be applied (see "
            "preview_personalization); other patients may have the same."
        )
    return warnings


# ---------------------------------------------------------------------------
# Simulating one model
# ---------------------------------------------------------------------------


def _engine_run(simulation):
    """The engine call (a child process). A seam, so tests can make it slow or fail."""
    return simulation.run()


def _configure(simulation, plan: CohortPlan) -> None:
    outputs = set(plan.outputs)
    for name in simulation.network.names:
        simulation.network[name].is_internal = name not in outputs
    settings = plan.settings
    simulation.param["sample_count"] = settings.sample_count
    simulation.param["max_time"] = settings.max_time
    simulation.param["time_tick"] = settings.time_tick
    simulation.param["seed_pseudorandom"] = settings.seed
    simulation.param["thread_count"] = settings.thread_count


def _failure(index: int | None, patient_id: str | None, error: str, diagnostic: str = "", seconds: float = 0.0) -> dict:
    return {
        "kind": "wt" if patient_id is None else "patient",
        "index": index,
        "patient_id": patient_id,
        "status": "failed",
        "outputs": None,
        "error": error,
        "diagnostic": diagnostic[-MAX_DIAGNOSTIC_CHARS:],
        "seconds": round(seconds, 3),
        "finished_at": utc_now().isoformat(),
    }


def simulate_one(
    model: LoadedModel,
    plan: CohortPlan,
    index: int | None,
    patient_id: str | None,
    trajectory_path: Path | None,
) -> dict:
    """Personalize, simulate and summarize one patient (``None`` is the WT reference).

    Never raises: any failure becomes a ``failed`` record, so one patient cannot stop a cohort.
    """
    started = time.monotonic()
    try:
        change = personalize(
            model,
            patient_id or "WT",
            list(plan.profiles) if patient_id is not None else [],
            rate_factor=plan.rate_factor,
            reset_inputs_to=plan.reset_inputs_to,
        )
        simulation = apply_changes(model, change.changes)
        _configure(simulation, plan)
        result = _engine_run(simulation)
    except Exception as exc:  # noqa: BLE001 - recorded, not raised
        logger.warning("Cohort simulation failed for %s: %s", patient_id or "WT", exc)
        return _failure(index, patient_id, f"{type(exc).__name__}: {exc}", seconds=time.monotonic() - started)
    directory = getattr(result, "_path", None)
    try:
        if getattr(result, "_err", 0):
            detail = getattr(result, "error_detail", "") or ""
            stderr = Path(directory, "engine_stderr.txt") if directory else None
            if stderr and stderr.is_file():
                detail = stderr.read_text(encoding="utf-8", errors="replace")
            return _failure(index, patient_id, "The MaBoSS engine failed.", detail, time.monotonic() - started)
        last = result.get_last_nodes_probtraj()
        row = last.iloc[0]
        # A node that is never ON has no column in the engine's table: its probability is 0.
        outputs = {name: float(row[name]) if name in row.index else 0.0 for name in plan.outputs}
        entropy = result.get_entropy_trajectory()["TH"]  # as in the original export
        if trajectory_path is not None:
            trajectory = result.get_nodes_probtraj()
            trajectory = trajectory.reindex(columns=list(plan.outputs), fill_value=0.0)
            trajectory.to_csv(trajectory_path, index_label="time")
        record = {
            "kind": "wt" if patient_id is None else "patient",
            "index": index,
            "patient_id": patient_id,
            "status": "ok",
            "outputs": outputs,
            "th": float(entropy.iloc[-1]),
            "final_time": float(last.index[0]),
            "changes": len(change.changes),
            "skipped": len(change.skipped),
            "seconds": round(time.monotonic() - started, 3),
            "finished_at": utc_now().isoformat(),
        }
        if plan.keep_states:
            # Engine labels such as "Out -- Z" (both ON) and "<nil>" (all outputs OFF).
            record["states"] = {str(k): float(v) for k, v in result.get_last_states_probtraj().iloc[0].items()}
        return record
    except Exception as exc:  # noqa: BLE001 - recorded, not raised
        logger.warning("Reading cohort results failed for %s: %s", patient_id or "WT", exc)
        return _failure(index, patient_id, f"Could not read the engine results: {exc}", seconds=time.monotonic() - started)
    finally:
        if directory:
            shutil.rmtree(directory, ignore_errors=True)


# ---------------------------------------------------------------------------
# Durable files
# ---------------------------------------------------------------------------


def _atomic_write_json(path: Path, payload: dict) -> None:
    temporary = path.with_name(f".{path.name}.tmp")
    with open(temporary, "w", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2, sort_keys=True)
        handle.flush()
        os.fsync(handle.fileno())
    os.replace(temporary, path)


def read_journal(path: Path) -> tuple[dict | None, dict[str, dict]]:
    """Return the WT record and the patient records, the last record of each winning.

    A final line cut short by a crash is ignored.
    """
    wt: dict | None = None
    patients: dict[str, dict] = {}
    if not path.is_file():
        return wt, patients
    for line in path.read_text(encoding="utf-8").splitlines():
        try:
            record = json.loads(line)
        except json.JSONDecodeError:
            continue
        if record.get("kind") == "wt":
            wt = record
        else:
            patients[record["patient_id"]] = record
    return wt, patients


def _versions() -> dict[str, str]:
    found = {}
    for package in ("mcp-biomodelling-servers", "maboss", "cmaboss"):
        try:
            found[package] = metadata.version(package)
        except metadata.PackageNotFoundError:
            found[package] = "unknown"
    return found


# ---------------------------------------------------------------------------
# A run
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class RunStatus:
    cohort_run_id: str
    state: str  # running | completed | cancelled | failed
    total: int
    done: int
    failed: int
    wt_status: str  # pending | ok | failed
    elapsed_seconds: float
    eta_seconds: float | None
    workers: int
    attempts: int
    failures: list[dict]
    patients_with_skipped_values: int
    error: str | None
    manifest_file: str
    journal_file: str

    @property
    def pending(self) -> int:
        return self.total - self.done - self.failed


class CohortRun:
    """One cohort run: its plan, its files, and the background thread working through it."""

    def __init__(
        self,
        run_id: str,
        session_id: str,
        model: LoadedModel,
        plan: CohortPlan,
        directory: Path,
    ) -> None:
        self.run_id = run_id
        self.session_id = session_id
        self.model = model
        self.plan = plan
        self.directory = directory
        self.manifest_path = safe_artifact_path(directory, f"cohort_{run_id}_manifest.json")
        self.journal_path = safe_artifact_path(directory, f"cohort_{run_id}_results.jsonl")
        self.state = "running"
        self.error: str | None = None
        self.attempts: list[dict] = []
        self.created_at = utc_now()
        self._lock = threading.RLock()
        self._journal_lock = threading.Lock()
        self._cancel = threading.Event()
        self._thread: threading.Thread | None = None
        self._wt: dict | None = None
        self._results: dict[str, dict] = {}
        self._attempt_started = 0.0
        self._attempt_ended: float | None = None
        self._attempt_done = 0
        self._patients_started = 0.0
        self._elapsed_before = 0.0  # wall seconds of the earlier attempts

    # -- paths ---------------------------------------------------------

    def trajectory_path(self, index: int | None) -> Path:
        label = "wt" if index is None else f"{index:05d}"
        return safe_artifact_path(self.directory, f"cohort_{self.run_id}_trajectory_{label}.csv")

    # -- lifecycle -----------------------------------------------------

    @property
    def active(self) -> bool:
        return self._thread is not None and self._thread.is_alive()

    def start(self) -> None:
        with self._lock:
            self._begin_attempt()
            self._write_manifest()
            self._spawn()

    def _begin_attempt(self) -> None:
        self.state = "running"
        self.error = None
        self._cancel.clear()
        self._attempt_started = time.monotonic()
        self._attempt_ended = None
        self._patients_started = 0.0
        self._attempt_done = 0
        self.attempts.append({"started_at": utc_now().isoformat(), "ended_at": None, "state": "running"})

    def _spawn(self) -> None:
        self._thread = threading.Thread(target=self._work, name=f"cohort-{self.run_id}", daemon=True)
        self._thread.start()

    def cancel(self) -> None:
        """Stop starting new simulations; those already running finish and are kept."""
        self._cancel.set()

    def join(self, timeout: float | None = None) -> None:
        thread = self._thread
        if thread is not None:
            thread.join(timeout)

    def resume(self, model: LoadedModel, profiles: dict[str, Profile]) -> int:
        """Simulate again what is missing or failed; returns how many simulations remain.

        The run is rebuilt from its journal and checked, by hash, against the model and the
        profiles it was started with.
        """
        with self._lock:
            if self.active:
                raise ValueError(f"Cohort run {self.run_id} is still running.")
            if model.revision != self.model.revision:
                raise ValueError("The session's model is not the one this run was started with.")
            for profile in self.plan.profiles:
                current = profiles.get(profile.name)
                if current is None or current.content_hash != profile.content_hash:
                    raise ValueError(f"Profile {profile.name!r} is no longer the one this run was started with.")
            self._load_journal()
            remaining = self._remaining()
            if not remaining and self._wt_ok():
                raise ValueError("Nothing to resume: every simulation of this run succeeded.")
            self._elapsed_before += (self._attempt_ended or time.monotonic()) - self._attempt_started
            self._begin_attempt()
            self._write_manifest()
            self._spawn()
            return len(remaining) + (0 if self._wt_ok() else 1)

    # -- state ---------------------------------------------------------

    def _load_journal(self) -> None:
        self._wt, self._results = read_journal(self.journal_path)

    def _wt_ok(self) -> bool:
        return self._wt is not None and self._wt["status"] == "ok"

    def _remaining(self) -> list[tuple[int, str]]:
        return [
            (index, patient)
            for index, patient in enumerate(self.plan.patients)
            if self._results.get(patient, {}).get("status") != "ok"
        ]

    def status(self) -> RunStatus:
        with self._lock:
            patients = self._results
            failed = [r for r in patients.values() if r["status"] == "failed"]
            ok = [r for r in patients.values() if r["status"] == "ok"]
            total = len(self.plan.patients)
            elapsed = self._elapsed_before + (self._attempt_ended or time.monotonic()) - self._attempt_started
            eta = None
            if self.state == "running" and self._attempt_done and self._patients_started:
                per_patient = (time.monotonic() - self._patients_started) / self._attempt_done
                eta = max(0.0, per_patient * (total - len(ok) - len(failed)))
            wt_status = "pending" if self._wt is None else self._wt["status"]
            return RunStatus(
                cohort_run_id=self.run_id,
                state=self.state,
                total=total,
                done=len(ok),
                failed=len(failed),
                wt_status=wt_status,
                elapsed_seconds=round(elapsed, 1),
                eta_seconds=None if eta is None else round(eta, 1),
                workers=self.plan.workers,
                attempts=len(self.attempts),
                failures=[
                    {"patient_id": r["patient_id"], "error": r["error"], "diagnostic": r.get("diagnostic", "")}
                    for r in sorted(failed, key=lambda r: r["index"])[:MAX_REPORTED_FAILURES]
                ],
                patients_with_skipped_values=sum(1 for r in ok if r.get("skipped")),
                error=self.error,
                manifest_file=str(self.manifest_path),
                journal_file=str(self.journal_path),
            )

    # -- the work ------------------------------------------------------

    def _record(self, record: dict) -> None:
        line = json.dumps(record, sort_keys=True)
        with self._journal_lock, open(self.journal_path, "a", encoding="utf-8") as journal:
            journal.write(line + "\n")
            journal.flush()
            os.fsync(journal.fileno())
        with self._lock:
            if record["kind"] == "wt":
                self._wt = record
            else:
                self._results[record["patient_id"]] = record
                self._attempt_done += 1

    def _work(self) -> None:
        try:
            if not self._wt_ok():
                wt = simulate_one(self.model, self.plan, None, None, self.trajectory_path(None))
                self._record(wt)
                if wt["status"] != "ok":
                    self._finish("failed", f"The WT reference simulation failed: {wt['error']} {wt['diagnostic']}".strip())
                    return
            if self._cancel.is_set():
                self._finish("cancelled")
                return
            stopped_early = self._simulate_patients()
            self._finish("cancelled" if stopped_early else "completed")
        except Exception as exc:  # noqa: BLE001 - the run must end in a recorded state
            logger.exception("Cohort run %s crashed", self.run_id)
            self._finish("failed", f"Internal error: {type(exc).__name__}: {exc}")

    def _simulate_patients(self) -> bool:
        """Simulate the missing patients; returns True if cancelled before all were started."""
        kept = set(self.plan.keep_trajectories)
        self._patients_started = time.monotonic()
        pending: dict[Future, tuple[int, str]] = {}
        queue = deque(self._remaining())
        stopped_early = False

        def submit(pool: ThreadPoolExecutor) -> bool:
            nonlocal stopped_early
            if not queue:
                return False
            if self._cancel.is_set():
                stopped_early = True
                return False
            index, patient = queue.popleft()
            path = self.trajectory_path(index) if patient in kept else None
            pending[pool.submit(simulate_one, self.model, self.plan, index, patient, path)] = (index, patient)
            return True

        with ThreadPoolExecutor(max_workers=self.plan.workers, thread_name_prefix=f"cohort-{self.run_id}") as pool:
            while len(pending) < self.plan.workers and submit(pool):
                pass
            while pending:
                finished, _ = wait(pending, return_when=FIRST_COMPLETED)
                for future in finished:
                    pending.pop(future)
                    self._record(future.result())
                while len(pending) < self.plan.workers and submit(pool):
                    pass
        return stopped_early

    def _finish(self, state: str, error: str | None = None) -> None:
        with self._lock:
            self.state = state
            self.error = error
            self._attempt_ended = time.monotonic()
            self.attempts[-1]["ended_at"] = utc_now().isoformat()
            self.attempts[-1]["state"] = state
            try:
                self._write_manifest()
            except OSError as exc:  # the session's files may have been removed under us
                logger.warning("Could not write the manifest of cohort run %s: %s", self.run_id, exc)

    # -- manifest ------------------------------------------------------

    def _write_manifest(self) -> None:
        plan = self.plan
        _atomic_write_json(
            self.manifest_path,
            {
                "cohort_run_id": self.run_id,
                "session_id": self.session_id,
                "state": self.state,
                "error": self.error,
                "created_at": self.created_at.isoformat(),
                "attempts": self.attempts,
                "model_revision": self.model.revision,
                "profiles": [
                    {"name": p.name, "kind": p.kind, "hash": p.content_hash} for p in plan.profiles
                ],
                "rate_factor": plan.rate_factor,
                "reset_inputs_to": plan.reset_inputs_to,
                "outputs": list(plan.outputs),
                "settings": {
                    "sample_count": plan.settings.sample_count,
                    "max_time": plan.settings.max_time,
                    "time_tick": plan.settings.time_tick,
                    "seed": plan.settings.seed,
                    "thread_count": plan.settings.thread_count,
                },
                "workers": plan.workers,
                "engine_versions": _versions(),
                "patients": list(plan.patients),
                "trajectories_kept": list(plan.keep_trajectories),
                "keep_states": plan.keep_states,
                "results_journal": self.journal_path.name,
            },
        )


def new_run_id() -> str:
    return uuid.uuid4().hex[:12]
