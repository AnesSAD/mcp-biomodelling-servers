"""Run the model review workflow against the installed NeKo."""

import os
import subprocess
import sys

import pytest


def test_real_neko_review_workflow(tmp_path):
    environment = os.environ.copy()
    environment["XDG_CONFIG_HOME"] = str(tmp_path / "config")
    completed = subprocess.run(
        [sys.executable, "-m", "tests.neko_review_workflow"], env=environment,
        capture_output=True, text=True, timeout=180,
    )
    if completed.returncode == 77 and not environment.get("NEKO_WAVE2_REQUIRED"):
        pytest.skip("Installed NeKo predates Wave 2.")
    assert completed.returncode == 0, completed.stdout + "\n" + completed.stderr
    assert "REAL_NEKO_REVIEW_OK" in completed.stdout
