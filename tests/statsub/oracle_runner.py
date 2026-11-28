"""Drive the 2009 ViaComplex v1.0 binary (the oracle) on a given input.

Shared by ``conftest.py`` (the live ``oracle`` fixture) and
``fixtures/freeze_oracle.py`` (which froze the recorded oracle outputs).

The exact command run for every oracle invocation is::

    cd <fresh tmp workdir holding codes.ini netmod.ini gfag_*.ini + inputs>
    printf 'set idmode <idmode>\\nset nboot <nboot>\\nset fdrcut <fdrcut>\\n'\
'set statfile out.csv\\nstat <expr> [<gfag>]\\nexit\\n' \\
      | LD_LIBRARY_PATH=$BIN $BIN/viacomplex.exe

Input files are copied into the workdir under short names (``expr.dat``,
``gfags.dat``) because the legacy command tokenizer ends a line at ``/``
(RULE-034), so paths cannot be passed to it.

A missing binary or a run that writes no ``out.csv`` raises
``OracleUnavailable``; the fixture turns that into a test FAILURE, never a skip.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path

try:
    from .. import reference as _reference
except ImportError:   # run as a script (fixtures/freeze_oracle.py)
    _reference = None


def oracle_bin() -> Path:
    """The folder holding v1.0's viacomplex.exe: $VIACOMPLEX_ORACLE_BIN, else bin/ViaComplex_cl_linux
    under the oracle folder (--oracle-dir / $VIACOMPLEX_ORACLE_DIR)."""
    if os.environ.get("VIACOMPLEX_ORACLE_BIN"):
        return Path(os.environ["VIACOMPLEX_ORACLE_BIN"])
    if _reference is not None:
        return _reference.oracle_bin()
    if os.environ.get("VIACOMPLEX_ORACLE_DIR"):
        return Path(os.environ["VIACOMPLEX_ORACLE_DIR"]) / "bin" / "ViaComplex_cl_linux"
    raise OracleUnavailable("set VIACOMPLEX_ORACLE_DIR (or VIACOMPLEX_ORACLE_BIN) to run v1.0")

# The legacy file is written in ISO-8859-1 (the glossary contains byte 0xB4).
LEGACY_ENCODING = "latin-1"


class OracleUnavailable(RuntimeError):
    """The oracle binary is missing or did not produce an output file."""


@dataclass(frozen=True)
class OracleRun:
    csv_text: str | None  # None when the legacy program wrote no out.csv
    console: str
    command: str


def oracle_command(expr_name: str, gfag_name: str | None, *, idmode: str,
                   nboot: int, fdrcut: float) -> str:
    stat = f"stat {expr_name}" + (f" {gfag_name}" if gfag_name else "")
    return (
        f"set idmode {idmode}\n"
        f"set nboot {nboot}\n"
        f"set fdrcut {fdrcut}\n"
        "set statfile out.csv\n"
        f"{stat}\n"
        "exit\n"
    )


def run_oracle_raw(expr: Path, gfag: Path | None = None, *, idmode: str = "symbol",
                   nboot: int = 1000, fdrcut: float = 0.05,
                   extra_stdin: str = "") -> OracleRun:
    exe = oracle_bin() / "viacomplex.exe"
    if not exe.is_file():
        raise OracleUnavailable(f"legacy oracle binary not found at {exe}")
    with tempfile.TemporaryDirectory(prefix="vc_oracle_") as wd:
        work = Path(wd)
        for ini in oracle_bin().glob("*.ini"):
            shutil.copy(ini, work / ini.name)
        shutil.copy(expr, work / "expr.dat")
        gfag_name = None
        if gfag is not None:
            shutil.copy(gfag, work / "gfags.dat")
            gfag_name = "gfags.dat"
        stdin = oracle_command("expr.dat", gfag_name, idmode=idmode,
                               nboot=nboot, fdrcut=fdrcut)
        if extra_stdin:
            stdin = stdin.replace("exit\n", extra_stdin + "exit\n")
        env = dict(os.environ, LD_LIBRARY_PATH=str(oracle_bin()))
        try:
            proc = subprocess.run([str(exe)], input=stdin.encode(), cwd=work, env=env,
                                  capture_output=True, timeout=120)
        except (OSError, subprocess.TimeoutExpired) as exc:
            raise OracleUnavailable(f"could not run the legacy oracle: {exc}") from exc
        console = proc.stdout.decode(LEGACY_ENCODING) + proc.stderr.decode(LEGACY_ENCODING)
        out = work / "out.csv"
        text = out.read_bytes().decode(LEGACY_ENCODING) if out.is_file() else None
        return OracleRun(csv_text=text, console=console, command=stdin)


def run_oracle(expr: Path, gfag: Path | None = None, **kw) -> str:
    """Run the oracle and return out.csv as text; raise if nothing was written."""
    run = run_oracle_raw(expr, gfag, **kw)
    if run.csv_text is None:
        raise OracleUnavailable(
            "legacy oracle wrote no out.csv.\n--- stdin ---\n" + run.command
            + "\n--- console ---\n" + run.console
        )
    return run.csv_text
