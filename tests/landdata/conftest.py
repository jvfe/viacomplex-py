"""Shared fixtures for the landscape rasteriser (viacomplex.grid) characterization suite (Phase 3).

The oracle is the instrumented v1.0 build in analysis/viacomplex/oracle/instrumented/:
  - `viacomplex_instr`      landdata/landdata_top stubbed: dumps the point set (points.dat);
  - `viacomplex_instr_grid` real landdata/landdata_top, landplot stubbed: dumps the grid (grid.dat).
A compat test feeds the first dump to `rasterise(..., compat_v1=True)` and compares with the second.

If a binary, its driver or a recorded baseline file is missing, the requesting test FAILS. It never
skips: a comparison that cannot run proves nothing.

Every test that compares against a legacy output (live oracle or recorded baseline) calls
`equivalence.record()`. The session prints `equivalence cases executed: N` and fails if equivalence
tests were selected but N is 0.

Pattern copied from the landtop suite (not imported: each module's test dir stands alone).

The live oracle is opt-in (--oracle-dir / $VIACOMPLEX_ORACLE_DIR, tests/README.md): tests that use
its fixtures are deselected when it is not configured. Recorded references are in tests/reference/.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

from .. import reference

TEST_DIR = Path(__file__).resolve().parent
GRID_BASELINE = reference.GRID_BASELINE
POINTS_BASELINE = reference.LAND_BASELINE

instr_runner = None   # the instrumented v1.0 driver, imported from --oracle-dir on first use


def _load_instr_runner():
    global instr_runner
    if instr_runner is None:
        d = str(reference.instrumented_dir())
        if d not in sys.path:
            sys.path.insert(0, d)
        try:
            import instr_runner as module  # noqa: E402
        except Exception as exc:   # a configured oracle that cannot load fails, never skips
            pytest.fail(f"cannot import instr_runner from {d}: {exc!r} (oracle tests must not skip)")
        instr_runner = module
    return instr_runner


class _EquivalenceCounter:
    def __init__(self) -> None:
        self.count = 0
        self.selected = 0

    def record(self, n: int = 1) -> None:
        self.count += n


_COUNTER = _EquivalenceCounter()


@pytest.fixture
def equivalence() -> _EquivalenceCounter:
    return _COUNTER


def pytest_collection_modifyitems(config, items):
    _COUNTER.selected = sum(1 for it in items if "equivalence" in getattr(it, "fixturenames", ()))


def pytest_terminal_summary(terminalreporter, exitstatus, config):
    terminalreporter.write_line(f"equivalence cases executed: {_COUNTER.count}")
    if _COUNTER.selected and _COUNTER.count == 0:
        terminalreporter.write_line("NOT PROVEN: equivalence tests were selected but none executed")


def pytest_sessionfinish(session, exitstatus):
    if _COUNTER.selected and _COUNTER.count == 0 and exitstatus == 0:
        session.exitstatus = 1


def _require_oracle():
    _load_instr_runner()
    for b in (instr_runner.INSTR_BIN, instr_runner.INSTR_GRID_BIN):
        if not Path(b).is_file():
            pytest.fail(f"instrumented oracle missing: {b} "
                        f"(build it with {reference.instrumented_dir() / 'build.sh'}; oracle tests must not skip)")


@pytest.fixture
def oracle():
    """The instr_runner module (run_land, run_landtop, run_grid), after checking both binaries.
    Its OracleUnavailable becomes a test failure."""
    _require_oracle()

    class _Oracle:
        def __getattr__(self, name):
            fn = getattr(instr_runner, name)
            if not callable(fn):
                return fn

            def call(*a, **kw):
                try:
                    return fn(*a, **kw)
                except instr_runner.OracleUnavailable as exc:
                    pytest.fail(str(exc))
            return call

    return _Oracle()


def require_file(path: Path) -> Path:
    """A missing recorded baseline is a failure, never a skip."""
    if not Path(path).is_file():
        pytest.fail(f"required oracle baseline file missing: {path}")
    return Path(path)


@pytest.fixture(autouse=True)
def _isolated_working_directory(tmp_path, monkeypatch):
    """Every test runs in its own temporary folder, so a command that writes to its default output
    (plot.pdf, stat.csv, file_rec.log) can never leave files in the source tree (verify finding,
    2026-11-28). Tests that need another folder still chdir there themselves."""
    monkeypatch.chdir(tmp_path)
