"""Session management for the PROFILE MCP server.

The MCP SDK may run synchronous handlers concurrently in worker threads.
Registry operations and accesses to each mutable session therefore use separate
locks: the manager lock protects session lifecycle metadata, while a
per-session lock serializes model, profile and artifact operations.

A session holds exactly one generic model (spec 01); loading another model
requires a new session so that profiles and runs always refer to one revision.
A session also holds named, immutable profiles (spec 02).
"""

from __future__ import annotations

import secrets
import time
import uuid
from collections.abc import Iterator
from contextlib import contextmanager
from contextvars import ContextVar
from dataclasses import dataclass, field
from threading import Condition, RLock

from .services.cohort import CohortRun
from .services.model import LoadedModel
from .services.profiles import Profile
from .services.runs import BackgroundRun
from .services.treatments import ScreenRun
from .services.workspace import Workspace


@dataclass
class ProfileSession:
    """Per-session state for one PROFILE workflow."""

    session_id: str
    model: LoadedModel | None = None
    profiles: dict[str, Profile] = field(default_factory=dict)
    workspace: Workspace | None = None  # the folder of interpretation rules (spec 12)
    runs: dict[str, CohortRun] = field(default_factory=dict)
    screens: dict[str, ScreenRun] = field(default_factory=dict)
    # Original patient ID -> pseudonym, so that one patient keeps one pseudonym per session.
    pseudonyms: dict[str, str] = field(default_factory=dict)
    created_at: float = field(default_factory=time.time)
    last_accessed: float = field(default_factory=time.time)
    _operation_lock: RLock = field(default_factory=RLock, init=False, repr=False, compare=False)
    # These lifecycle fields are protected by ProfileSessionManager._condition.
    _lease_count: int = field(default=0, init=False, repr=False, compare=False)
    _retired: bool = field(default=False, init=False, repr=False, compare=False)

    def touch(self) -> None:
        with self._operation_lock:
            self._touch_unlocked()

    def _touch_unlocked(self) -> None:
        self.last_accessed = time.time()

    def set_model(self, model: LoadedModel) -> None:
        with self._operation_lock:
            self.model = model
            self._touch_unlocked()

    def require_model(self) -> LoadedModel:
        if self.model is None:
            raise RuntimeError("No model loaded in this session. Call load_model() first.")
        return self.model

    def set_workspace(self, workspace: Workspace) -> None:
        with self._operation_lock:
            self.workspace = workspace
            self._touch_unlocked()

    def require_workspace(self) -> Workspace:
        if self.workspace is None:
            raise RuntimeError(
                "No workspace is open in this session. Call open_workspace(path) first: it holds the "
                "interpretation rules and the data they run on."
            )
        return self.workspace

    def add_profile(self, profile: Profile) -> None:
        """Store a profile under its name. Names are never reused within a session."""
        with self._operation_lock:
            if profile.name in self.profiles:
                raise ValueError(
                    f"A profile named {profile.name!r} is already loaded in this session. "
                    "Profiles are immutable so that runs stay tied to their data: load the "
                    "corrected file under a new name."
                )
            self.profiles[profile.name] = profile
            self._touch_unlocked()

    def get_profile(self, name: str) -> Profile:
        with self._operation_lock:
            try:
                return self.profiles[name]
            except KeyError:
                loaded = ", ".join(self.profiles) or "none"
                raise ValueError(f"No profile named {name!r} in this session (loaded: {loaded}).") from None

    def pseudonym_for(self, patient_id: str) -> str:
        """A random stand-in for a patient ID. A hash would be reversible from known barcodes."""
        with self._operation_lock:
            if patient_id not in self.pseudonyms:
                self.pseudonyms[patient_id] = f"patient-{secrets.token_hex(6)}"
            return self.pseudonyms[patient_id]

    def active_runs(self) -> list[BackgroundRun]:
        """Background jobs still working: cohort runs and treatment screens."""
        with self._operation_lock:
            return [job for job in (*self.runs.values(), *self.screens.values()) if job.active]

    def _admit(self, job: BackgroundRun) -> None:
        """A session works on one background job at a time, whatever its kind."""
        active = self.active_runs()
        if active:
            raise ValueError(
                f"{active[0].label} {active[0].run_id} is still running in this session. Wait for it "
                f"({active[0].status_tool}), or stop it with {active[0].cancel_tool}."
            )

    def add_run(self, run: CohortRun) -> None:
        """Store a run; a session works on one cohort or screen at a time."""
        with self._operation_lock:
            self._admit(run)
            self.runs[run.run_id] = run
            self._touch_unlocked()

    def add_screen(self, screen: ScreenRun) -> None:
        with self._operation_lock:
            self._admit(screen)
            self.screens[screen.run_id] = screen
            self._touch_unlocked()

    def get_run(self, run_id: str | None) -> CohortRun:
        """The run named ``run_id``, or the most recent one when it is omitted."""
        with self._operation_lock:
            return self._lookup(self.runs, run_id, none="No cohort run in this session. Start one with run_cohort().",
                                noun="cohort run", listing="runs")

    def get_screen(self, screen_id: str | None) -> ScreenRun:
        """The screen named ``screen_id``, or the most recent one when it is omitted."""
        with self._operation_lock:
            return self._lookup(self.screens, screen_id,
                                none="No treatment screen in this session. Start one with screen_treatments().",
                                noun="treatment screen", listing="screens")

    @staticmethod
    def _lookup(jobs: dict, job_id: str | None, *, none: str, noun: str, listing: str):
        if not jobs:
            raise ValueError(none)
        if job_id is None:
            return list(jobs.values())[-1]
        matches = [jid for jid in jobs if jid == job_id or jid.startswith(job_id)]
        if len(matches) != 1:
            raise ValueError(f"No {noun} {job_id!r} in this session ({listing}: {', '.join(jobs)}).")
        return jobs[matches[0]]

    def cancel_runs(self, *, wait: bool) -> None:
        jobs = [*self.runs.values(), *self.screens.values()]
        for job in jobs:
            job.cancel()
        if wait:
            for job in jobs:
                job.join()

    def snapshot(self, *, is_default: bool) -> dict:
        """Return a consistent, serialization-safe view of this session."""
        with self._operation_lock:
            model = self.model
            return {
                "has_model": model is not None,
                "node_count": len(model.nodes) if model else 0,
                "model_revision": model.revision if model else None,
                "profile_count": len(self.profiles),
                "created_at": self.created_at,
                "last_accessed": self.last_accessed,
                "is_default": is_default,
            }


_active_session = ContextVar[ProfileSession | None](
    "profile_active_session",
    default=None,
)


# ---------------------------------------------------------------------------
# Session manager
# ---------------------------------------------------------------------------


class ProfileSessionManager:
    """Manage PROFILE sessions and lease their mutable state to handlers."""

    def __init__(self, max_sessions: int = 15) -> None:
        self._sessions: dict[str, ProfileSession] = {}
        self._default_session_id: str | None = None
        self._lock = RLock()
        self._condition = Condition(self._lock)
        self._max_sessions = max_sessions

    def _resolve_session_id(self, session_id: str) -> str | None:
        """Resolve an exact or unique prefix session ID to a full UUID."""
        if not isinstance(session_id, str):
            return None
        if session_id in self._sessions:
            return session_id

        matches = [sid for sid in self._sessions if sid.startswith(session_id)]
        if len(matches) == 1:
            return matches[0]
        return None

    # -- CRUD ----------------------------------------------------------

    def _retire_session_unlocked(self, session: ProfileSession) -> None:
        """Remove a session from the registry and reject future leases."""
        self._sessions.pop(session.session_id, None)
        session._retired = True
        session.cancel_runs(wait=False)
        if self._default_session_id == session.session_id:
            self._default_session_id = next(iter(self._sessions), None)

    def _create_session_unlocked(self, *, set_as_default: bool) -> str:
        if len(self._sessions) >= self._max_sessions:
            idle_sessions = [
                session
                for session in self._sessions.values()
                if session._lease_count == 0 and not session.active_runs()
            ]
            if not idle_sessions:
                raise RuntimeError(
                    "PROFILE session limit reached while every session is active. "
                    "Retry after an in-flight operation completes."
                )
            oldest = min(idle_sessions, key=lambda session: session.last_accessed)
            self._retire_session_unlocked(oldest)

        sid = str(uuid.uuid4())
        self._sessions[sid] = ProfileSession(session_id=sid)
        if set_as_default or self._default_session_id is None:
            self._default_session_id = sid
        return sid

    def create_session(self, set_as_default: bool = True) -> str:
        with self._condition:
            return self._create_session_unlocked(
                set_as_default=set_as_default,
            )

    @contextmanager
    def create_session_scope(
        self,
        *,
        set_as_default: bool = True,
    ) -> Iterator[ProfileSession]:
        """Create and lease a session before another handler can use it."""
        with self._condition:
            session_id = self._create_session_unlocked(
                set_as_default=set_as_default,
            )
            session = self._sessions[session_id]
            session._lease_count += 1
            self._condition.notify_all()

        try:
            with session._operation_lock:
                token = _active_session.set(session)
                try:
                    yield session
                finally:
                    _active_session.reset(token)
        finally:
            with self._condition:
                session._lease_count -= 1
                self._condition.notify_all()

    def ensure_session(self, session_id: str | None = None) -> ProfileSession:
        """Resolve a session or atomically create the initial/default session."""
        with self._condition:
            sid = session_id if session_id is not None else self._default_session_id
            resolved_id = self._resolve_session_id(sid) if sid is not None else None
            if resolved_id is not None:
                session = self._sessions[resolved_id]
                session.last_accessed = time.time()
                return session

            if session_id is not None:
                raise KeyError(f"Unknown PROFILE session: {session_id}")

            new_id = self._create_session_unlocked(set_as_default=True)
            return self._sessions[new_id]

    def get_session(self, session_id: str | None = None) -> ProfileSession | None:
        """Return a session for identity checks; use session_scope for model access."""
        with self._condition:
            sid = session_id if session_id is not None else self._default_session_id
            if sid is None:
                return None
            resolved_id = self._resolve_session_id(sid)
            if resolved_id is None:
                return None
            sess = self._sessions.get(resolved_id)
            if sess:
                sess.last_accessed = time.time()
            return sess

    def list_sessions(self) -> dict[str, dict]:
        with self._condition:
            sessions = list(self._sessions.values())
            default_session_id = self._default_session_id
            for session in sessions:
                session._lease_count += 1

        try:
            return {
                session.session_id: session.snapshot(
                    is_default=session.session_id == default_session_id,
                )
                for session in sessions
            }
        finally:
            with self._condition:
                for session in sessions:
                    session._lease_count -= 1
                self._condition.notify_all()

    def set_default(self, session_id: str) -> bool:
        with self._condition:
            resolved_id = self._resolve_session_id(session_id)
            if resolved_id is not None:
                self._default_session_id = resolved_id
                return True
            return False

    def delete_session(self, session_id: str) -> bool:
        """Retire a session and wait for every admitted operation to finish."""
        with self._condition:
            resolved_id = self._resolve_session_id(session_id)
            if resolved_id is None:
                return False

            session = self._sessions[resolved_id]
            self._retire_session_unlocked(session)
            self._condition.notify_all()
            while session._lease_count:
                self._condition.wait()
            return True

    def get_default_session_id(self) -> str | None:
        with self._condition:
            return self._default_session_id

    @contextmanager
    def session_scope(
        self,
        session_id: str | None = None,
    ) -> Iterator[ProfileSession]:
        """Lease and exclusively access one session for an atomic operation.

        Admission is protected by the manager condition, but waiting for the
        per-session lock never holds the registry lock. This prevents a queued
        operation on one session from blocking independent sessions.
        """
        with self._condition:
            session = self.ensure_session(session_id)
            session._lease_count += 1
            self._condition.notify_all()

        try:
            with session._operation_lock:
                session._touch_unlocked()
                token = _active_session.set(session)
                try:
                    yield session
                finally:
                    _active_session.reset(token)
        finally:
            with self._condition:
                session._lease_count -= 1
                self._condition.notify_all()


# ---------------------------------------------------------------------------
# Module-level singleton + helpers
# ---------------------------------------------------------------------------

session_manager = ProfileSessionManager()


def ensure_session(session_id: str | None = None) -> ProfileSession:
    """Return the requested session, auto-creating a default if none exists."""
    if not isinstance(session_id, str):
        session_id = None
    active_session = _active_session.get()
    if active_session is not None and (
        session_id is None
        or active_session.session_id == session_id
        or active_session.session_id.startswith(session_id)
    ):
        return active_session
    return session_manager.ensure_session(session_id)
