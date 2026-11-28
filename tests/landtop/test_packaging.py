"""The installed distribution works outside pytest (whose `pythonpath` setting hides packaging bugs).

viacomplex is a namespace package spread over the statsub, landsub and landtop distributions.
"""
from __future__ import annotations

import subprocess
import sys
import sysconfig
from pathlib import Path


def _clean_python(code: str) -> subprocess.CompletedProcess:
    # -I: no PYTHONPATH, no cwd on sys.path; only what the installed distributions provide.
    return subprocess.run([sys.executable, "-I", "-c", code], capture_output=True, text=True)


def test_namespace_spans_all_distributions():
    r = _clean_python("import viacomplex.io, viacomplex.network, viacomplex.land, viacomplex.topology, "
                      "viacomplex.landtop_cli; print('ok')")
    assert r.returncode == 0 and r.stdout.strip() == "ok", r.stderr


def test_rule029_builtin_model_overlap_points_when_installed():
    r = _clean_python("from viacomplex.land import load_builtin_model; from viacomplex.topology import "
                      "overlap_points; print(len(overlap_points(load_builtin_model('symbol')[0], compat_v1=True)))")
    assert r.returncode == 0, r.stderr
    assert r.stdout.split() == ["9150"]


def test_console_script_runs():
    # one package, one script since the 2026-11-28 merge: `viacomplex landtop`
    script = Path(sysconfig.get_path("scripts")) / "viacomplex"
    r = subprocess.run([str(script), "landtop", "--help"], capture_output=True, text=True)
    assert r.returncode == 0 and "--points" in r.stdout, r.stderr
