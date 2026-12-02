"""The unified command runs each workflow end to end on the shipped sample data."""
from __future__ import annotations

import subprocess
import sys
import sysconfig
from pathlib import Path

import viacomplex

from .conftest import LEGACY_CL_SOURCE, shipped
from viacomplex.legacy_texts import ABOUT_V1, CITATIONS_V1
from viacomplex.main import main


def test_stat_land_landtop_write_their_outputs(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    ab = shipped("expression_a_b.dat")
    assert main(["stat", str(ab), "--nboot", "1000", "--seed", "1"]) == 0
    assert (tmp_path / "stat.csv").read_bytes().startswith(b"ViaComplex V.2.0")
    assert main(["land", str(ab), "--samp", "2", "--landfile", "two.pdf"]) == 0
    assert (tmp_path / "two.pdf").read_bytes()[:5] == b"%PDF-"
    assert main(["landtop", "gmmodel", "--type3d", "3d_surface", "--landfile", "top.eps"]) == 0
    assert (tmp_path / "top.eps").read_bytes()[:4] == b"%!PS"


def test_python_dash_m_and_the_installed_script(tmp_path):
    r = subprocess.run([sys.executable, "-I", "-m", "viacomplex", "version"], capture_output=True, text=True)
    assert r.returncode == 0 and f"viacomplex {viacomplex.__version__}" in r.stdout, r.stderr
    script = Path(sysconfig.get_path("scripts")) / "viacomplex"
    r = subprocess.run([str(script), "--help"], capture_output=True, text=True)
    assert r.returncode == 0 and "landtop" in r.stdout


def test_only_one_distribution_declares_the_viacomplex_script():
    from importlib.metadata import distributions
    owners = [d.metadata["Name"] for d in distributions()
              for ep in d.entry_points if ep.group == "console_scripts" and ep.name == "viacomplex"]
    assert owners == ["viacomplex"]          # one distribution since the 2026-11-28 merge


def test_about_and_citations_are_v1_text_verbatim():
    # oracle comparison: the only test that reads v1.0 source (tests/reference/ViaComplex_cl.f90) (brief Phase 4 exit criterion).
    # The full sequence of printed lines, in order, from each v1.0 subroutine (review L6).
    import re
    src = LEGACY_CL_SOURCE.read_bytes().decode("latin-1").replace("\r", "").split("\n")

    def printed(name):
        i = next(k for k, l in enumerate(src) if re.match(rf"\s*subroutine {name}\(\)", l))
        out = []
        for l in src[i + 1:]:
            if re.match(r"\s*end subroutine", l):
                break
            m = re.match(r"\s*print \*,\s*'(.*)'\s*$", l.rstrip())
            if m and m.group(1).strip() and set(m.group(1).strip()) != {"-"}:
                out.append(m.group(1).replace("''", "'").strip())
        return out

    def ours(text):
        return [l.strip() for l in text.splitlines() if l.strip() and set(l.strip()) != {"-"}]

    assert ours(ABOUT_V1) == printed("about")
    assert ours(CITATIONS_V1) == printed("citations")


def test_one_distribution_with_gplv3_or_later_and_only_the_viacomplex_script():
    # 2026-11-28: packages merged into one; licence GPL-3.0-or-later (brief Q11)
    from importlib.metadata import distribution, distributions
    d = distribution("viacomplex")
    assert d.metadata["License-Expression"] == "GPL-3.0-or-later"
    assert d.version == viacomplex.__version__   # metadata and code agree (one source)
    names = {x.metadata["Name"] for x in distributions()}
    assert not names & {"viacomplex-land", "viacomplex-landtop", "viacomplex-cli",
                        "viacomplex-landscape-grid", "viacomplex-landscape-plot"}
    scripts = {ep.name for ep in d.entry_points if ep.group == "console_scripts"}
    assert scripts == {"viacomplex"}
