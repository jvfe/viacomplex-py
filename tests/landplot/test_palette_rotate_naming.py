"""Palette (RULE-032), rotation (RULE-030, RULE-040) and figure file naming (RULE-065).

Each is checked against a literal transcription of landplot.f90 (helpers.py) and against the
contract's fixes (D-29, D-37).
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from .helpers import LEGACY_BANDS, legacy_landfile, legacy_palette, legacy_rotate
from viacomplex.render import _BANDS, ROTATIONS, output_path, rotate, two_state_colours


# ----------------------------------------------------------------------------- RULE-032 palette
def test_rule032_palette_has_256_rgb_rows_in_20_bands():
    pal = two_state_colours()
    assert pal.shape == (256, 3)
    assert len({tuple(r) for r in pal.tolist()}) == 20
    assert ((pal >= 0) & (pal <= 1)).all()


def test_rule032_index_gets_the_band_whose_range_contains_it():
    pal = two_state_colours()
    lo = 0
    for hi, rgb in _BANDS:
        assert np.allclose(pal[lo:hi + 1], rgb), (lo, hi)
        lo = hi + 1
    assert lo == 256


def test_rule032_band_colours_and_order_are_v1s():
    assert [rgb for _, rgb in _BANDS] == [rgb for _, rgb in LEGACY_BANDS]


@pytest.mark.parametrize("index, rgb", [
    (0, (0.096, 0, 0.32)), (12, (0.096, 0, 0.32)), (13, (0.048, 0, 0.512)),
    (126, (0, 1.0, 0.288)), (127, (0.352, 1.0, 0)),          # z = 0.5 -> yellow-green (RULE-032 example)
    (241, (1.0, 0, 0)), (242, (0.896, 0, 0)), (255, (0.896, 0, 0)),
])
def test_rule032_hand_checked_indices(index, rgb):
    assert np.allclose(two_state_colours()[index], rgb)


def test_rule032_indices_1_to_254_equal_what_v1_actually_set():
    # Legacy fact: setind(i-1) before the colour is computed gives index m the colour of band
    # counter m+1, which is the band whose (counter-1) range contains m. So for every index v1.0
    # defined, the port has the same colour; there is no visible one-band shift.
    legacy, pal = legacy_palette(), two_state_colours()
    for m in range(1, 255):
        assert np.allclose(pal[m], legacy[m]), m


def test_rule032_fix_defines_index_0_and_255():
    # v1.0: index 0 = uninitialised xn (garbage), index 255 never set. Port: first and last band.
    legacy = legacy_palette()
    assert legacy[0] is None and 255 not in legacy
    pal = two_state_colours()
    assert np.allclose(pal[0], LEGACY_BANDS[0][1]) and np.allclose(pal[255], LEGACY_BANDS[-1][1])


# ----------------------------------------------------------------------------- RULE-030 rotation
@pytest.fixture
def m():
    return np.arange(1, 1 + 5 * 5, dtype=float).reshape(5, 5) + np.random.default_rng(0).random((5, 5))


@pytest.mark.parametrize("clockw", ROTATIONS)
def test_rule030_rotation_matches_landplot_loops(m, clockw):
    assert np.array_equal(rotate(m, clockw), legacy_rotate(m, clockw))


def test_rule030_formulas_1_based(m):
    n = 5
    t90, t180, t270 = rotate(m, "90"), rotate(m, "180"), rotate(m, "270")
    for i in range(1, n + 1):
        for j in range(1, n + 1):
            v = m[i - 1, j - 1]
            assert t90[j - 1, n + 1 - i - 1] == v           # T(j, n+1-i) = M(i,j)
            assert t180[n + 1 - i - 1, n + 1 - j - 1] == v  # T(n+1-i, n+1-j)
            assert t270[n + 1 - j - 1, i - 1] == v          # T(n+1-j, i)


def test_rule030_spec_example_m11_goes_to_t1_82():
    m = np.zeros((82, 82)); m[0, 0] = 1
    assert rotate(m, "90")[0, 81] == 1


def test_rule030_compositions(m):
    r = lambda a, c: rotate(a, c)
    assert np.array_equal(r(r(r(r(m, "90"), "90"), "90"), "90"), m)
    assert np.array_equal(r(r(m, "90"), "90"), r(m, "180"))
    assert np.array_equal(r(r(m, "90"), "270"), m)
    assert np.array_equal(r(m, "null"), m)


def test_rule030_returns_a_copy(m):
    out = rotate(m, "null")
    out[0, 0] = -1
    assert m[0, 0] != -1


@pytest.mark.parametrize("bad", ["45", "NULL", "Null", "", "90 ", "-90", "360", None])
def test_rule030_rule040_unknown_rotation_raises(m, bad):
    # v1.0 2D: identity; 3D: matrix left undefined. Port: an error (D-37).
    with pytest.raises(ValueError):
        rotate(m, bad)


# ----------------------------------------------------------------------------- RULE-065 naming
@pytest.mark.parametrize("given, path, fmt, v1", [
    ("plot.pdf", "plot.pdf", "pdf", ("plot.pdf", "pdf")),
    ("results", "results.pdf", "pdf", ("results.pdf", "pdf")),
    ("fig.eps", "fig.eps", "eps", ("fig.eps", "eps")),
    ("fig.PDF", "fig.PDF", "pdf", ("fig.PDF.pdf", "pdf")),            # fixed: any case kept
    ("FIG.EPS", "FIG.EPS", "eps", ("FIG.EPS.pdf", "pdf")),
    ("fig.ps", "fig.ps", "ps", ("fig.ps.ps", "ps")),                  # fixed: no growth
    ("fig.Ps", "fig.Ps", "ps", ("fig.Ps.pdf", "pdf")),
    ("a.ps", "a.ps", "ps", ("a.ps.pdf", "pdf")),                      # fixed: length-4 rule gone
    ("plot.jpg", "plot.jpg.pdf", "pdf", ("plot.jpg.pdf", "pdf")),
    ("archive.tar.gz", "archive.tar.gz.pdf", "pdf", ("archive.tar.gz.pdf", "pdf")),
    ("x.pdfx", "x.pdfx.pdf", "pdf", ("x.pdfx.pdf", "pdf")),
])
def test_rule065_output_path_table(given, path, fmt, v1):
    assert output_path(given) == (Path(path), fmt)
    assert legacy_landfile(given) == v1                     # what v1.0 did, for the record


def test_rule065_directories_are_kept(tmp_path):
    assert output_path(tmp_path / "sub" / "fig") == (tmp_path / "sub" / "fig.pdf", "pdf")
    assert output_path(tmp_path / "fig.EPS") == (tmp_path / "fig.EPS", "eps")


@pytest.mark.parametrize("given", ["plot.pdf", "results", "fig.ps", "fig.PDF", "a.ps", "x.jpg", "fig.eps"])
def test_rule065_nothing_grows(given):
    first, fmt = output_path(given)
    assert output_path(first) == (first, fmt)
    assert output_path(str(first)) == (first, fmt)


def test_rule065_legacy_fact_ps_grows_every_run():
    name = "fig.ps"
    for want in ("fig.ps.ps", "fig.ps.ps.ps"):
        name, _ = legacy_landfile(name)                     # v1.0 wrote it back to the setting
        assert name == want
