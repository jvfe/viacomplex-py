"""viacomplex.grid.geometry: the settings mapping (landdata.f90:69-107, landdata_top.f90:50-88).

  RULE-013 alpha = 0.1 - 0.1*c/100, c >= 100 -> 99, c <= 0 -> 0
  RULE-014 side  = int(r/100*210 + 30), r clamped to [0, 100]
  RULE-015 beta  = 0.2*z/100 - 0.2, z clamped to [0, 100]
  RULE-016 k     = max(int(s/100*18), 1), s <= 0 -> 1, s > 100 -> 100
  RULE-017 extent = 1 + |beta| - beta, diagonal = extent*sqrt(2), step = extent/(side-1)
Expected values are hand-computed; compat values are the float32 results v1.0's REAL arithmetic
gives (the side for fractional resolutions is confirmed live in test_compat_live.py).
"""

from __future__ import annotations

import math

import numpy as np
import pytest

from viacomplex.grid import GridGeometry, Settings, geometry


def g(**kw) -> GridGeometry:
    return geometry(Settings(**kw))


def gc(**kw) -> GridGeometry:
    return geometry(Settings(**kw), compat_v1=True)


def test_settings_defaults_rule039():
    assert Settings() == Settings(contrast=50, resolution=25, zoom=50, smoothness=50)


# ----------------------------------------------------------------------------- RULE-013
@pytest.mark.parametrize("contrast, alpha", [
    (50, 0.05), (0, 0.1), (25, 0.075), (12.5, 0.0875), (99, 0.001),
    (100, 0.001),        # clamped to 99
    (150, 0.001),        # clamped to 99
    (99.5, 0.0005),      # below 100: not clamped
    (-5, 0.1),           # clamped to 0
])
def test_rule013_contrast_to_alpha(contrast, alpha):
    assert g(contrast=contrast).alpha == pytest.approx(alpha, abs=1e-15)


def test_rule013_contrast_100_and_99_are_identical():
    assert g(contrast=100) == g(contrast=99)


# ----------------------------------------------------------------------------- RULE-014
@pytest.mark.parametrize("resolution, side", [
    (25, 82), (0, 30), (100, 240), (50, 135), (12.5, 56), (10, 51), (99.99, 239),
    (101, 240), (-1, 30),
])
def test_rule014_resolution_to_side(resolution, side):
    assert g(resolution=resolution).side == side


# ----------------------------------------------------------------------------- RULE-015
@pytest.mark.parametrize("zoom, beta", [(50, -0.1), (0, -0.2), (100, 0.0), (25, -0.15), (150, 0.0), (-10, -0.2)])
def test_rule015_zoom_to_beta(zoom, beta):
    assert g(zoom=zoom).beta == pytest.approx(beta, abs=1e-15)


# ----------------------------------------------------------------------------- RULE-016
@pytest.mark.parametrize("smoothness, k", [
    (50, 9), (5, 1), (0, 1), (100, 18), (120, 18), (-3, 1), (99, 17), (11.2, 2), (5.56, 1),
    (12, 2), (5.5556, 1), (33.3, 5), (30, 5),
])
def test_rule016_smoothness_to_k(smoothness, k):
    assert g(smoothness=smoothness).k == k


def test_rule016_smoothness_0_and_5_give_k1():
    assert g(smoothness=0).k == g(smoothness=5).k == 1


# ----------------------------------------------------------------------------- RULE-017
def test_rule017_defaults():
    geo = g()
    assert geo.extent == pytest.approx(1.2, abs=1e-15)
    assert geo.step == pytest.approx(1.2 / 81, abs=1e-15)          # 0.0148148
    assert geo.diagonal == pytest.approx(1.2 * math.sqrt(2), abs=1e-14)   # 1.69706
    assert round(geo.step, 7) == 0.0148148 and round(geo.diagonal, 5) == 1.69706


@pytest.mark.parametrize("zoom, extent", [(100, 1.0), (0, 1.4), (25, 1.3)])
def test_rule017_extent_is_one_minus_twice_beta(zoom, extent):
    geo = g(zoom=zoom, resolution=0)
    assert geo.extent == pytest.approx(extent, abs=1e-15)
    assert geo.step == pytest.approx(extent / 29, abs=1e-15)
    assert geo.diagonal == pytest.approx(extent * math.sqrt(2), abs=1e-14)


def test_rule017_grid_spans_beta_to_beta_plus_extent():
    geo = g(zoom=0, resolution=100)
    assert geo.beta + (geo.side - 1) * geo.step == pytest.approx(geo.beta + geo.extent, abs=1e-12)


# ----------------------------------------------------------------------------- compat (float32)
def test_rule013_to_017_compat_values_are_float32_defaults():
    geo = gc()
    assert geo.alpha == float(np.float32(0.05))            # 0.1f - 0.1f*0.5f is exactly 0.05f
    assert geo.beta == float(np.float32(-0.1))             # -0.10000000149011612
    assert geo.extent == float(np.float32(1.2))            # 1.2000000476837158
    assert geo.side == 82 and geo.k == 9
    assert geo.step == float(np.float32(np.float32(1.2) / np.float32(81)))
    assert geo.diagonal == 1.6970562934875488


def test_rule013_compat_contrast_99_alpha_float32():
    # 0.1f - 0.1f*(99f/100f) in REAL: 0.0010000020265579224, not 0.001
    assert gc(contrast=99).alpha == 0.0010000020265579224
    assert gc(contrast=100).alpha == gc(contrast=99).alpha


@pytest.mark.parametrize("resolution, compat_side, default_side", [
    (3.333333, 37, 36), (14.285714, 60, 59), (1.428571, 33, 32),
])
def test_rule014_compat_side_rounds_in_float32(resolution, compat_side, default_side):
    # (r/100)*210+30 lands just above an integer in float32 and just below in float64. v1.0 gives
    # the float32 value (live-confirmed for 3.333333 in test_compat_live.py). Reported by the test
    # engineer and fixed (D-39): default mode computes the integer side in float32 too.
    assert gc(resolution=resolution).side == compat_side
    assert g(resolution=resolution).side == compat_side != default_side


@pytest.mark.parametrize("kw", [dict(), dict(resolution=0), dict(resolution=100), dict(zoom=0),
                                dict(zoom=100), dict(smoothness=0), dict(smoothness=100),
                                dict(contrast=0), dict(contrast=100)])
def test_rule013_to_017_compat_and_default_agree_on_integers(kw):
    a, b = g(**kw), gc(**kw)
    assert (a.side, a.k) == (b.side, b.k)
    for f in ("alpha", "beta", "extent", "diagonal", "step"):
        assert getattr(a, f) == pytest.approx(getattr(b, f), rel=1e-6, abs=1e-7)
