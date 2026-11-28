"""Where the tests find v1.0's reference material. Everything needed by default is in this folder,
so the suite runs from a source checkout or an sdist alone.

- reference/baseline/: outputs recorded from the instrumented ViaComplex V1.0 (stat reports, land
  and landtop points, grids; grids are gzipped). Recorded by analysis/viacomplex/oracle/run in the
  modernization repository.
- reference/v1_bundle.sha256: SHA-256 of the 2009 bundle's data files. The package ships
  byte-identical copies (src/viacomplex/examples, src/viacomplex/data); `shipped()` returns the
  package copy after checking it against the 2009 hash, so tests still compare against v1.0's files.
- reference/ViaComplex_cl.f90: v1.0's command-line source, for the verbatim about/citations texts.

The live oracle (v1.0's 32-bit binaries and the instrumented build) is not shipped. Tests that run
it are opt-in: pass --oracle-dir=PATH (or set VIACOMPLEX_ORACLE_DIR) to the folder that holds
bin/ViaComplex_cl_linux/ and instrumented/ (analysis/viacomplex/oracle in the modernization
repository). Without it they are deselected, and the run says how many.
"""

from __future__ import annotations

import gzip
import hashlib
import os
from functools import cache
from pathlib import Path

import pytest

import viacomplex

REFERENCE = Path(__file__).resolve().parent / "reference"
BASELINE = REFERENCE / "baseline"
STAT_BASELINE = BASELINE / "stat"
LAND_BASELINE = BASELINE / "land"
GRID_BASELINE = BASELINE / "grid"
LEGACY_CL_SOURCE = REFERENCE / "ViaComplex_cl.f90"
PACKAGE = Path(viacomplex.__file__).resolve().parent

ORACLE_ENV = "VIACOMPLEX_ORACLE_DIR"
# Fixtures that execute v1.0 binaries; a test using one needs the oracle.
ORACLE_FIXTURES = frozenset({"oracle", "oracle_raw", "instr", "instr_top", "instr_raw"})
_oracle_dir: Path | None = None


def set_oracle_dir(path: str | os.PathLike | None) -> None:
    global _oracle_dir
    _oracle_dir = Path(path).resolve() if path else None


def oracle_dir() -> Path:
    """The live oracle folder. Only oracle tests call this, and they are selected only when it is
    configured; a configured folder that is missing pieces fails the test (never skips)."""
    if _oracle_dir is None:
        pytest.fail(f"this test runs the v1.0 oracle: pass --oracle-dir=PATH or set {ORACLE_ENV}")
    return _oracle_dir


def oracle_bin() -> Path:
    return oracle_dir() / "bin" / "ViaComplex_cl_linux"


def instrumented_dir() -> Path:
    return oracle_dir() / "instrumented"


@cache
def _bundle_hashes() -> dict[str, str]:
    out = {}
    for line in (REFERENCE / "v1_bundle.sha256").read_text().splitlines():
        digest, name = line.split(maxsplit=1)
        out[name.lstrip("*")] = digest
    return out


def shipped(name: str) -> Path:
    """A data file of the 2009 bundle, as shipped in the package, verified against its 2009 hash."""
    want = _bundle_hashes().get(name)
    if want is None:
        pytest.fail(f"{name} is not a recorded file of the v1.0 bundle")
    for folder in ("examples", "data"):
        p = PACKAGE / folder / name
        if p.is_file():
            got = hashlib.sha256(p.read_bytes()).hexdigest()
            if got != want:
                pytest.fail(f"{p} differs from v1.0's {name} (sha256 {got}, expected {want})")
            return p
    pytest.fail(f"v1.0 bundle file {name} is not in the package (examples/ or data/)")


def read_reference(path: Path) -> bytes:
    """A recorded file; grids are stored gzipped (grid.dat -> grid.dat.gz)."""
    gz = path.with_name(path.name + ".gz")
    if not path.is_file() and gz.is_file():
        return gzip.decompress(gz.read_bytes())
    if not path.is_file():
        pytest.fail(f"recorded v1.0 reference file missing: {path}")
    return path.read_bytes()


def reference_exists(path: Path) -> bool:
    return path.is_file() or path.with_name(path.name + ".gz").is_file()
