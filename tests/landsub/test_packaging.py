"""The installed distributions work outside pytest (whose `pythonpath` setting hides packaging bugs).

Regression: both editable installs once wrote `_editable_impl_viacomplex.pth`, so the second
overwrote the first and the `viacomplex-land` script failed with ModuleNotFoundError.
"""
from __future__ import annotations

import subprocess
import sys
import sysconfig
from pathlib import Path


def _clean_python(code: str) -> subprocess.CompletedProcess:
    # -I: no PYTHONPATH, no cwd on sys.path; only what the installed distributions provide.
    return subprocess.run([sys.executable, "-I", "-c", code], capture_output=True, text=True)


def test_namespace_spans_phase1_and_phase2_distributions():
    r = _clean_python("import viacomplex.io, viacomplex.stats, viacomplex.network, viacomplex.land, "
                      "viacomplex.land_cli; print('ok')")
    assert r.returncode == 0 and r.stdout.strip() == "ok", r.stderr


def test_bundled_model_files_are_reachable_when_installed():
    r = _clean_python("from viacomplex.land import load_builtin_model; n, g = load_builtin_model('symbol'); "
                      "print(len(n.nodes), len(n.links), g[0])")
    assert r.returncode == 0, r.stderr
    assert r.stdout.split() == ["180", "1175", "AIFM1"]


def test_console_script_runs():
    # one package, one script since the 2026-11-28 merge: `viacomplex land`
    script = Path(sysconfig.get_path("scripts")) / "viacomplex"
    r = subprocess.run([str(script), "land", "--help"], capture_output=True, text=True)
    assert r.returncode == 0 and "--points" in r.stdout, r.stderr
