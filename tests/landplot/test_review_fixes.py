"""Regressions for the Phase 3 architecture review (renderer side)."""
from __future__ import annotations

import re
import subprocess
import sys

import numpy as np
import pytest

from viacomplex.grid import Settings, rasterise
from viacomplex.render import Caption, draw

CAP = Caption(overlap=False, builtin_model=True)


@pytest.fixture(scope="module")
def big():
    rng = np.random.default_rng(0)
    xy = rng.uniform(0.05, 1, (400, 2))
    return rasterise(xy, (rng.uniform(1, 9, 400), rng.uniform(1, 9, 400)), Settings(resolution=100),
                     mode="two_sample")


def test_h3_surface_draws_every_row_and_column(big, monkeypatch):
    from mpl_toolkits.mplot3d import Axes3D
    seen = {}
    real = Axes3D.plot_surface

    def spy(self, X, Y, Z, *a, **kw):
        seen.update(kw)
        return real(self, X, Y, Z, *a, **kw)
    monkeypatch.setattr(Axes3D, "plot_surface", spy)
    draw(big, "/dev/null", CAP, plot_type="3d_surface", fmt="pdf")
    assert seen["rcount"] == seen["ccount"] == 240


def test_m1_postscript_page_is_a4(tmp_path, big):
    out = draw(big, tmp_path / "f.ps", CAP)
    head = out.read_bytes()[:4000].decode("latin-1")
    llx, lly, urx, ury = map(int, re.search(r"%%BoundingBox: (-?\d+) (-?\d+) (-?\d+) (-?\d+)", head).groups())
    assert "%%DocumentPaperSizes: a4" in head                           # A4 page, not US letter
    assert lly >= 0 and ury <= 842 and llx >= 0 and urx <= 596          # A4 (595.3 x 841.9 pt, rounded up)


def test_m2_import_leaves_the_backend_alone():
    code = ("import matplotlib; matplotlib.use('pdf'); import viacomplex.render; "
            "print(matplotlib.get_backend())")
    r = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
    assert r.returncode == 0 and r.stdout.strip() == "pdf", r.stderr


def test_m2_no_pyplot_figures_are_registered(tmp_path, big):
    import matplotlib.pyplot as plt
    before = plt.get_fignums()
    draw(big, tmp_path / "f.pdf", CAP)
    assert plt.get_fignums() == before


def test_l3_pdf_embeds_truetype_not_type3(tmp_path, big):
    raw = draw(big, tmp_path / "f.pdf", CAP).read_bytes()
    assert b"/Type3" not in raw and (b"/TrueType" in raw or b"/FontFile2" in raw)


def test_d50_surface_uses_v1_dislin_view(big, monkeypatch):
    # UAT feedback: v1.0's view3d(1.7,-2.5,15) on an axis3d(100,100,80) box with z from -1 to 3
    from mpl_toolkits.mplot3d import Axes3D
    seen = {}
    real = Axes3D.view_init

    def spy(self, elev=None, azim=None, *a, **kw):
        seen.update(elev=elev, azim=azim)
        return real(self, elev, azim, *a, **kw)
    monkeypatch.setattr(Axes3D, "view_init", spy)
    real_lim = Axes3D.set_zlim
    monkeypatch.setattr(Axes3D, "set_zlim", lambda self, *a, **k: (seen.__setitem__("zlim", a), real_lim(self, *a, **k))[1])
    draw(big, "/dev/null", CAP, plot_type="3d_surface", fmt="pdf")
    assert seen["elev"] == pytest.approx(40.91, abs=0.01) and seen["azim"] == pytest.approx(-68.20, abs=0.01)
    assert seen["zlim"] == (-1, 3)
