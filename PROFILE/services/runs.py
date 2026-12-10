"""What cohort runs (spec 04) and treatment screens (spec 06) have in common.

Both work in a background thread, feed a pool of worker threads, append each
finished simulation to a journal file as soon as it is ready (which is what makes
them resumable), rewrite a manifest at every state change, and can be cancelled.
This module holds that machinery; what a run simulates and how it is resumed is
left to the subclasses.
"""
from __future__ import annotations

import json
import logging
import os
import threading
import time
from collections import deque
from collections.abc import Callable, Iterable, Iterator
from concurrent.futures import FIRST_COMPLETED, Future, ThreadPoolExecutor, wait
from importlib import metadata
from pathlib import Path
from typing import Any

from mcp_biomodelling_servers.artifact_manager import safe_artifact_path
from mcp_biomodelling_servers.timestamps import utc_now

from .model import LoadedModel

logger = logging.getLogger(__name__)


def atomic_write_json(path: Path, payload: dict) -> None:
    temporary = path.with_name(f".{path.name}.tmp")
    with open(temporary, "w", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2, sort_keys=True)
        handle.flush()
        os.fsync(handle.fileno())
    os.replace(temporary, path)


def read_records(path: Path) -> Iterator[dict]:
    """The records of a journal, in file order. A final line cut short by a crash is ignored."""
    if not path.is_file():
        return
    for line in path.read_text(encoding="utf-8").splitlines():
        try:
            yield json.loads(line)
        except json.JSONDecodeError:
            continue


def engine_versions() -> dict[str, str]:
    found = {}
    for package in ("mcp-biomodelling-servers", "maboss", "cmaboss"):
        try:
            found[package] = metadata.version(package)
        except metadata.PackageNotFoundError:
            found[package] = "unknown"
    return found


class BackgroundRun:
    """A run working through simulations in the background and journalling each result."""

    label = "Run"  # how messages name it
    status_tool = ""  # the tools a message points to
    cancel_tool = ""

    def __init__(self, run_id: str, session_id: str, model: LoadedModel, directory: Path, *, prefix: str) -> None:
        self.run_id = run_id
        self.session_id = session_id
        self.model = model
        self.directory = directory
        self.manifest_path = safe_artifact_path(directory, f"{prefix}_{run_id}_manifest.json")
        self.journal_path = safe_artifact_path(directory, f"{prefix}_{run_id}_results.jsonl")
        self.state = "running"
        self.error: str | None = None
        self.attempts: list[dict] = []
        self.created_at = utc_now()
        self._lock = threading.RLock()
        self._journal_lock = threading.Lock()
        self._cancel = threading.Event()
        self._thread: threading.Thread | None = None
        self._attempt_started = 0.0
        self._attempt_ended: float | None = None
        self._attempt_done = 0
        self._pool_started = 0.0
        self._elapsed_before = 0.0  # wall seconds of the earlier attempts

    # -- hooks ---------------------------------------------------------

    def _manifest(self) -> dict:
        raise NotImplementedError

    def _work(self) -> None:
        raise NotImplementedError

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
        self._pool_started = 0.0
        self._attempt_done = 0
        self.attempts.append({"started_at": utc_now().isoformat(), "ended_at": None, "state": "running"})

    def _spawn(self) -> None:
        self._thread = threading.Thread(target=self._work, name=f"{self.label}-{self.run_id}".replace(" ", "-"), daemon=True)
        self._thread.start()

    def _restart(self) -> None:
        """Begin a new attempt on the same run (the caller holds the lock and has checked it)."""
        self._elapsed_before += (self._attempt_ended or time.monotonic()) - self._attempt_started
        self._begin_attempt()
        self._write_manifest()
        self._spawn()

    def cancel(self) -> None:
        """Stop starting new simulations; those already running finish and are kept."""
        self._cancel.set()

    def join(self, timeout: float | None = None) -> None:
        thread = self._thread
        if thread is not None:
            thread.join(timeout)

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
                logger.warning("Could not write the manifest of %s %s: %s", self.label.lower(), self.run_id, exc)

    # -- status helpers --------------------------------------------------

    def elapsed_seconds(self) -> float:
        return self._elapsed_before + (self._attempt_ended or time.monotonic()) - self._attempt_started

    def eta_seconds(self, remaining: int) -> float | None:
        """Time left for ``remaining`` simulations, from this attempt's pace; ``None`` while unknown."""
        if self.state == "running" and self._attempt_done and self._pool_started:
            per_simulation = (time.monotonic() - self._pool_started) / self._attempt_done
            return max(0.0, per_simulation * remaining)
        return None

    # -- files -----------------------------------------------------------

    def _manifest_common(self) -> dict:
        return {
            "session_id": self.session_id,
            "state": self.state,
            "error": self.error,
            "created_at": self.created_at.isoformat(),
            "attempts": self.attempts,
            "model_revision": self.model.revision,
            "engine_versions": engine_versions(),
            "results_journal": self.journal_path.name,
        }

    def _write_manifest(self) -> None:
        atomic_write_json(self.manifest_path, self._manifest())

    def _append_journal(self, record: dict) -> None:
        line = json.dumps(record, sort_keys=True)
        with self._journal_lock, open(self.journal_path, "a", encoding="utf-8") as journal:
            journal.write(line + "\n")
            journal.flush()
            os.fsync(journal.fileno())

    # -- the pool --------------------------------------------------------

    def _run_pool(self, units: Iterable, simulate: Callable[[Any], dict], record: Callable[[dict], None], workers: int) -> bool:
        """Simulate ``units`` in a pool, handing each result to ``record``.

        Returns True if cancelled before every unit was started. ``simulate`` must not raise.
        """
        queue = deque(units)
        pending: dict[Future, object] = {}
        stopped_early = False
        if not self._pool_started:
            self._pool_started = time.monotonic()

        def submit(pool: ThreadPoolExecutor) -> bool:
            nonlocal stopped_early
            if not queue:
                return False
            if self._cancel.is_set():
                stopped_early = True
                return False
            unit = queue.popleft()
            pending[pool.submit(simulate, unit)] = unit
            return True

        with ThreadPoolExecutor(max_workers=workers, thread_name_prefix=f"{self.label}-{self.run_id}".replace(" ", "-")) as pool:
            while len(pending) < workers and submit(pool):
                pass
            while pending:
                finished, _ = wait(pending, return_when=FIRST_COMPLETED)
                for future in finished:
                    pending.pop(future)
                    record(future.result())
                while len(pending) < workers and submit(pool):
                    pass
        return stopped_early
