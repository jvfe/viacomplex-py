"""Shared fixtures for the landtop (ViaComplex `landtop`) characterization suite.

The `instr_top` fixture drives the instrumented v1.0 build (gfortran, landdata_top replaced by a
stub that dumps the points it receives; see analysis/viacomplex/oracle/instrumented/). When the oracle is configured but the binary or its driver is missing, the requesting test FAILS. It never skips, because a comparison
that cannot run proves nothing. A missing recorded baseline or frozen fixture fails the same way.

Every test that actually compares against a legacy output (live oracle, frozen oracle fixture or
recorded baseline) calls `equivalence.record()`. The session prints
`equivalence cases executed: N` and fails if equivalence tests were selected but N is 0.

Copied from the landsub suite (not imported: each module's test dir stands alone).

The live oracle is opt-in (--oracle-dir / $VIACOMPLEX_ORACLE_DIR, tests/README.md): tests that use
its fixtures are deselected when it is not configured. Recorded references are in tests/reference/.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

from .. import reference

TEST_DIR = Path(__file__).resolve().parent
FIXTURES = TEST_DIR / "fixtures"
SYNTHETIC = FIXTURES / "synthetic"
FROZEN = FIXTURES / "oracle"
BASELINE_DIR = reference.LAND_BASELINE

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
    if not Path(instr_runner.INSTR_BIN).is_file():
        pytest.fail(f"instrumented oracle missing: {instr_runner.INSTR_BIN} "
                    f"(build it with {reference.instrumented_dir() / 'build.sh'}; oracle tests must not skip)")


@pytest.fixture
def instr_top():
    """Callable: instr_top(network=None) -> InstrRun. None runs `landtop gmmodel`.

    Fails the test (never skips) when the instrumented binary is missing or cannot run.
    """
    _require_oracle()

    def _run(network: Path | None = None):
        try:
            return instr_runner.run_landtop(Path(network) if network is not None else None)
        except instr_runner.OracleUnavailable as exc:
            pytest.fail(str(exc))

    return _run


@pytest.fixture
def instr_raw():
    """Callable: instr_raw(stdin, files={name: path}) -> InstrRun, for command lines that
    run_landtop cannot express (e.g. `landtop` with no argument). Fails, never skips."""
    _require_oracle()

    def _run(stdin: str, files: dict[str, Path] | None = None):
        try:
            return instr_runner._run(stdin, dict(files or {}))
        except instr_runner.OracleUnavailable as exc:
            pytest.fail(str(exc))

    return _run


def require_file(path: Path) -> Path:
    """A missing recorded fixture, baseline or shipped data file is a failure, never a skip."""
    if not Path(path).is_file():
        pytest.fail(f"required oracle fixture/baseline/data file missing: {path}")
    return Path(path)


def shipped(name: str) -> Path:
    return reference.shipped(name)


@pytest.fixture
def baseline_dir() -> Path:
    if not BASELINE_DIR.is_dir():
        pytest.fail(f"recorded baseline directory missing: {BASELINE_DIR}")
    return BASELINE_DIR


def synthetic_cases() -> list[str]:
    """Names of the fixtures/synthetic/<case> directories (collection-time; empty dir = failure)."""
    if not SYNTHETIC.is_dir():
        return ["<fixtures/synthetic missing>"]
    names = sorted(p.name for p in SYNTHETIC.iterdir() if p.is_dir())
    return names or ["<fixtures/synthetic empty>"]


def synthetic(name: str) -> tuple[dict, Path]:
    """(case.json, network file: net.dat (Medusa) or net.net (Pajek))."""
    d = SYNTHETIC / name
    meta = json.loads(require_file(d / "case.json").read_text())
    return meta, require_file(d / meta["file"])


def frozen(name: str) -> str:
    """points.dat text recorded by fixtures/freeze_oracle.py."""
    return require_file(FROZEN / name / "points.dat").read_bytes().decode("latin-1")


@pytest.fixture(autouse=True)
def _isolated_working_directory(tmp_path, monkeypatch):
    """Every test runs in its own temporary folder, so a command that writes to its default output
    (plot.pdf, stat.csv, file_rec.log) can never leave files in the source tree (verify finding,
    2026-11-28). Tests that need another folder still chdir there themselves."""
    monkeypatch.chdir(tmp_path)
