"""Shared fixtures for the statsub (ViaComplex `stat`) characterization suite.

The `oracle` fixture runs the 2009 binary. It is opt-in (--oracle-dir /
$VIACOMPLEX_ORACLE_DIR, tests/README.md): tests that use it are deselected when it
is not configured. When it is configured but the binary is missing or fails to
write its output, the requesting test FAILS (it never skips): a comparison that
cannot run proves nothing. Recorded references are in tests/reference/.

Every test that actually compares against a legacy output (live oracle, frozen
oracle fixture or recorded BASELINE) calls `equivalence.record()`. The session
prints `equivalence cases executed: N` and fails if equivalence tests were
selected but N is 0.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from .. import reference
from .oracle_runner import OracleUnavailable, oracle_bin, run_oracle, run_oracle_raw

TEST_DIR = Path(__file__).resolve().parent
FIXTURES = TEST_DIR / "fixtures"
SYNTHETIC = FIXTURES / "synthetic"
FROZEN = FIXTURES / "oracle"
SAMPLE_EXPR = reference.shipped("expression_a_b.dat")   # verified against v1.0
BASELINE_DIR = reference.STAT_BASELINE
shipped = reference.shipped
IDMODES = ["symbol", "unigene", "uniprot", "refseq", "entrez", "emblpeptide", "emblgene"]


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


@pytest.fixture
def oracle():
    """Callable: oracle(expr, gfag=None, *, idmode='symbol', nboot=1000, fdrcut=0.05) -> CSV text.

    Fails the test (never skips) when the legacy binary is missing or writes nothing.
    """
    exe = oracle_bin() / "viacomplex.exe"
    if not exe.is_file():
        pytest.fail(f"legacy oracle binary missing: {exe} (oracle tests must not skip)")

    def _run(expr: Path, gfag: Path | None = None, **kw) -> str:
        try:
            return run_oracle(Path(expr), Path(gfag) if gfag else None, **kw)
        except OracleUnavailable as exc:
            pytest.fail(str(exc))

    return _run


@pytest.fixture
def oracle_raw():
    """Like `oracle` but returns the OracleRun (csv_text may be None) for error-path checks."""
    exe = oracle_bin() / "viacomplex.exe"
    if not exe.is_file():
        pytest.fail(f"legacy oracle binary missing: {exe} (oracle tests must not skip)")

    def _run(expr: Path, gfag: Path | None = None, **kw):
        try:
            return run_oracle_raw(Path(expr), Path(gfag) if gfag else None, **kw)
        except OracleUnavailable as exc:
            pytest.fail(str(exc))

    return _run


def require_file(path: Path) -> Path:
    """A missing recorded fixture/baseline is a failure, never a skip."""
    if not path.is_file():
        pytest.fail(f"required oracle fixture/baseline missing: {path}")
    return path


@pytest.fixture
def sample_expr() -> Path:
    return require_file(SAMPLE_EXPR)


@pytest.fixture
def baseline_dir() -> Path:
    if not BASELINE_DIR.is_dir():
        pytest.fail(f"recorded baseline directory missing: {BASELINE_DIR}")
    return BASELINE_DIR


def synthetic(name: str) -> tuple[Path, Path]:
    d = SYNTHETIC / name
    return require_file(d / "expr.dat"), require_file(d / "gfags.dat")


def ranks_without_zero_gene(dest: Path) -> tuple[Path, Path]:
    """The 'ranks' fixture with the zero-total gene Z1 (0,0) removed from the expression file.

    2026-11-28 (p conditioned on defined draws): with Z1 in the pool each group's n_def is its own
    Binomial count, so the max-ratio groups gA/gB/gC no longer tie exactly. Without Z1 every draw
    is defined (n_def = nboot), so they tie at p = 1/(nboot+1) exactly. gF (gene Z1) becomes a
    group with no matched gene, NA like gG. The GFAG list is unchanged.
    """
    e, g = synthetic("ranks")
    dest.mkdir(parents=True, exist_ok=True)
    lines = e.read_text().splitlines()
    kept = [l for l in lines if l.split()[1:2] != ["Z1"]]
    assert len(kept) == len(lines) - 1
    e2, g2 = dest / "expr.dat", dest / "gfags.dat"
    e2.write_text("\n".join(kept) + "\n")
    g2.write_text(g.read_text())
    return e2, g2


def frozen_runs(name: str) -> list[str]:
    runs = sorted((FROZEN / name).glob("run*.csv"))
    if not runs:
        pytest.fail(f"frozen oracle runs missing for {name} in {FROZEN / name}")
    return [p.read_bytes().decode("latin-1") for p in runs]


FROZEN_NBOOT = 5000  # nboot used by fixtures/freeze_oracle.py


@pytest.fixture(autouse=True)
def _isolated_working_directory(tmp_path, monkeypatch):
    """Every test runs in its own temporary folder, so a command that writes to its default output
    (plot.pdf, stat.csv, file_rec.log) can never leave files in the source tree (verify finding,
    2026-11-28). Tests that need another folder still chdir there themselves."""
    monkeypatch.chdir(tmp_path)
