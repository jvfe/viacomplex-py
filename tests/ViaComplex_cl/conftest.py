"""Shared fixtures for the Phase 4 suite (the unified `viacomplex` command)."""
from __future__ import annotations

from pathlib import Path

import pytest

from .. import reference

# Sample inputs ship inside the package (examples/), verified against the 2009 bundle's hashes, so
# these tests run without the legacy binary (review M2) and from an sdist.
shipped = reference.shipped
LEGACY_CL_SOURCE = reference.LEGACY_CL_SOURCE


@pytest.fixture(autouse=True)
def _isolated_working_directory(tmp_path, monkeypatch):
    """Every test runs in its own temporary folder, so a command that writes to its default output
    (plot.pdf, stat.csv, file_rec.log) can never leave files in the source tree (verify finding,
    2026-11-28). Tests that need another folder still chdir there themselves."""
    monkeypatch.chdir(tmp_path)
