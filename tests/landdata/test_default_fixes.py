"""Default mode: the intended differences from v1.0, each pinned with a constructed case.

  q2l / D-31  exact k-nearest mean; ties by input order, data points before floor points
              (RULE-023, reviewed "wrong": v1.0 never lets merged point k be chosen)
  D-32        every data point counts (RULE-022: v1.0 drops points at or past the last column)
  D-33        the exp/ctr normalisation uses the true maximum (RULE-024: v1.0 skips column 1 of
              rows 2+)
  D-34        LandscapeError for < 2 points, no positive signal, no positive coordinate
  D-36        overlap with pairs_once=True uses k = ceil(k/2)
Where none of these applies, default and compat agree (test_default_agrees_with_compat_...).
Grids are [i, j] with j flipped (RULE-024): computed column j is plotted column side-1-j.
"""

from __future__ import annotations

import math

import numpy as np
import pytest

from .helpers import (flip, ref_assemble_v1, ref_default, ref_floor_mask, ref_normalise_coords,
                     ref_normalise_coords_range,
                     ref_positions)
from viacomplex.grid import LandscapeError, Settings, geometry, rasterise

NEGX = np.array([[-0.25, 0.2], [-0.25, 0.7], [1.0, 1.0], [0.5, 0.5], [0.3, 0.0]])   # A B C D E
NEGX_EXP = np.array([1.0, 9.0, 8.0, 2.0, 7.0])
NEGX_CTR = np.array([3.0, 1.0, 2.0, 6.0, 2.0])    # z = .25 .9 .8 .25 .777…
K1 = Settings(resolution=0, smoothness=0)


def v1_merged(coords, s):
    geo = geometry(s, compat_v1=True)
    xy = ref_normalise_coords(np.asarray(coords, dtype=np.float32), np.float32)
    pos = ref_positions(geo.beta, geo.step, geo.side, np.float32)
    floor = ref_floor_mask(xy, pos, geo.alpha, geo.diagonal)
    return xy, pos, floor, ref_assemble_v1(xy, floor, pos)


def nearest_cell(point, pos):
    i = int(np.argmin(np.abs(pos - point[0])))
    j = int(np.argmin(np.abs(pos - point[1])))
    return i, j


# ----------------------------------------------------------------------------- Q2l / D-31
@pytest.mark.parametrize("seed", [0, 1, 2])
@pytest.mark.parametrize("mode", ["two_sample", "one_sample", "overlap"])
@pytest.mark.parametrize("kw", [dict(resolution=0), dict(resolution=0, smoothness=100),
                                dict(resolution=0, smoothness=0, contrast=90, zoom=0)])
def test_q2l_rule023_default_is_exact_knn_mean(seed, mode, kw):
    rng = np.random.default_rng(seed)
    n = 25
    xy = rng.uniform(0.05, 1.0, (n, 2))
    exp, ctr = rng.uniform(1, 100, n), rng.uniform(1, 100, n)
    if mode == "one_sample":
        ctr = np.ones(n)
    channels = (exp,) if mode == "overlap" else (exp, ctr)
    grids, ambiguous, *_ = ref_default(xy, channels, mode, **kw)
    floor_only = (not np.max(grids[0]) > 0) if mode == "overlap" else \
        not (np.max(grids[1]) > 0 and np.max(grids[2]) > 0)
    if floor_only:
        # every cell took floor points only: an error, not a 0/0 or blank figure (D-34 extended)
        with pytest.raises(LandscapeError):
            rasterise(xy, channels, Settings(**kw), mode=mode)
        return
    land = rasterise(xy, channels, Settings(**kw), mode=mode)
    assert ambiguous.mean() < 0.01
    ok = ~flip(ambiguous)
    want_plot = grids[1] if mode == "one_sample" else grids[0]
    want_ctl = grids[0] if mode == "overlap" else grids[2]
    np.testing.assert_allclose(np.asarray(land.plotted)[ok], flip(want_plot)[ok], rtol=0, atol=1e-12)
    np.testing.assert_allclose(np.asarray(land.control)[ok], flip(want_ctl)[ok], rtol=0, atol=1e-12)


def _dyadic_layout(extra):
    """resolution 1.5 -> side 33 and zoom 100 -> beta 0, step 1/32: every position is k/32 exactly.
    Unit-square corners make the normalisation the identity, so all distances below are exact."""
    corners = [[0, 0], [1, 0], [0, 1], [1, 1]]
    return np.array(corners + extra, dtype=float)


S_DYADIC = Settings(resolution=1.5, zoom=100, contrast=90, smoothness=12)   # side 33, k 2, alpha .01


def test_d31_tie_data_point_before_floor_point():
    # cell C = (16, 16) at (0.5, 0.5) is floor (nearest data is 1/32 away > alpha 0.01). Its
    # nearest point is its own floor point (d = 0); at d = 1/32 a data point D and three floor
    # points tie. k = 2 takes D, the data point, first: the cell's z is z_D/2.
    geo = geometry(S_DYADIC)
    assert (geo.side, geo.k, geo.beta, geo.step) == (33, 2, 0.0, 1 / 32)
    xy = _dyadic_layout([[0.5, 0.5 + 1 / 32]])
    exp = np.array([1.0, 1, 1, 1, 3.0])
    ctr = np.array([1.0, 1, 1, 1, 1.0])          # z_D = 0.75
    land = rasterise(xy, (exp, ctr), S_DYADIC, mode="two_sample")
    assert land.plotted[16, 32 - 16] == pytest.approx(0.375, abs=1e-15)


def test_d31_tie_between_data_points_goes_to_input_order():
    # two data points tie with each other and with floor points at d = 1/32 from cell (16, 16):
    # the one listed first wins, whichever it is
    d1, d2 = [0.5, 0.5 + 1 / 32], [0.5 + 1 / 32, 0.5]
    exp = np.array([1.0, 1, 1, 1, 3.0, 1.0])
    ctr = np.array([1.0, 1, 1, 1, 1.0, 3.0])     # z = 0.75 then 0.25
    a = rasterise(_dyadic_layout([d1, d2]), (exp, ctr), S_DYADIC, mode="two_sample")
    b = rasterise(_dyadic_layout([d2, d1]), (exp, ctr), S_DYADIC, mode="two_sample")
    assert a.plotted[16, 16] == pytest.approx(0.75 / 2, abs=1e-15)
    assert b.plotted[16, 16] == pytest.approx(0.75 / 2, abs=1e-15)   # first listed is z = 0.75 again
    c = rasterise(_dyadic_layout([d2, d1]), (exp[[0, 1, 2, 3, 5, 4]], ctr[[0, 1, 2, 3, 5, 4]]),
                  S_DYADIC, mode="two_sample")
    assert c.plotted[16, 16] == pytest.approx(0.25 / 2, abs=1e-15)   # same points, other order


def test_q2l_rule023_v1_excluded_point_is_the_nearest():
    # A' and B' (x' = -0.125) lie left of the first column (beta = -0.1): v1.0 inserts them first,
    # so B is merged point 1, the one v1.0 can never choose with k = 1. B is the nearest point of
    # cell (0, j*): default gives z_B there, compat does not.
    xy32, pos32, floor, merged = v1_merged(NEGX, K1)
    assert merged[:2] == [("data", 0), ("data", 1)]                     # precondition
    i, j = nearest_cell(xy32[1], pos32)
    assert i == 0 and not floor[i, j]
    side = len(pos32)
    default = rasterise(NEGX, (NEGX_EXP, NEGX_CTR), K1, mode="two_sample")
    compat = rasterise(NEGX.astype(np.float32), (NEGX_EXP.astype(np.float32), NEGX_CTR.astype(np.float32)),
                       K1, mode="two_sample", compat_v1=True)
    # default scales by the range (RULE-020, 2026-11-28): find B's cell in its own coordinates
    di, dj = nearest_cell(ref_normalise_coords_range(NEGX)[1], ref_positions(*_bsp(K1)))
    assert default.plotted[di, side - 1 - dj] == pytest.approx(0.9, abs=1e-15)
    assert compat.plotted[i, side - 1 - j] != pytest.approx(0.9, abs=1e-3)


# ----------------------------------------------------------------------------- D-32
def test_d32_rule022_point_at_last_column_counts():
    # C' = (1.125, 1.0) is past the last column (1.1): v1.0 drops it, default keeps it
    xy32, pos32, floor, merged = v1_merged(NEGX, K1)
    assert ("data", 2) not in merged and xy32[2, 0] >= pos32[-1]       # precondition
    i, j = nearest_cell(xy32[2], pos32)
    side = len(pos32)
    assert i == side - 1 and not floor[i, j]
    default = rasterise(NEGX, (NEGX_EXP, NEGX_CTR), K1, mode="two_sample")
    compat = rasterise(NEGX.astype(np.float32), (NEGX_EXP.astype(np.float32), NEGX_CTR.astype(np.float32)),
                       K1, mode="two_sample", compat_v1=True)
    # default: range scaling keeps every point inside the grid, and C keeps its value at its cell
    di, dj = nearest_cell(ref_normalise_coords_range(NEGX)[2], ref_positions(*_bsp(K1)))
    assert default.plotted[di, side - 1 - dj] == pytest.approx(0.8, abs=1e-15)
    assert compat.plotted[i, side - 1 - j] == 0.0          # only floor points are left nearby


# ----------------------------------------------------------------------------- D-33
def test_d33_rule024_maximum_in_column_1_is_found():
    # P' = (0.5, -0.125) sits below the first row: its cells are (i*, 0), i* >= 2, the column
    # v1.0's maximum search skips. One-sample: plotted = exp / max(exp grid).
    xy = np.array([[0.5, -0.25], [0, 1], [1, 1], [0.2, 0.5], [0.8, 0.3]], dtype=float)
    exp = np.array([10.0, 1, 2, 3, 4])
    ones = np.ones(5)
    default = rasterise(xy, (exp, ones), K1, mode="one_sample")
    compat = rasterise(xy.astype(np.float32), (exp.astype(np.float32), ones.astype(np.float32)), K1,
                       mode="one_sample", compat_v1=True)
    assert default.plotted.max() == 1.0                  # the true maximum (D-33)
    side = compat.geometry.side
    i, jp = np.unravel_index(np.argmax(compat.plotted), compat.plotted.shape)
    assert jp == side - 1 and i >= 1                     # v1.0: the maximum sits in computed column 0
    assert compat.plotted.max() > 1.0                    # …which its search skips, so it divided by less


# ----------------------------------------------------------------------------- D-34
@pytest.mark.parametrize("coords, exp, ctr, mode", [
    (np.empty((0, 2)), [], [], "two_sample"),
    ([[0.5, 0.5]], [1.0], [1.0], "two_sample"),
    ([[0.5, 0.5]], [1.0], [1.0], "one_sample"),
    ([[0.5, 0.5]], [1.0], None, "overlap"),
    ([[0.2, 0.3], [0.6, 0.9]], [0.0, 0.0], [1.0, 2.0], "two_sample"),      # exp all zero
    ([[0.2, 0.3], [0.6, 0.9]], [1.0, 2.0], [0.0, 0.0], "two_sample"),      # ctr all zero
    ([[0.2, 0.3], [0.6, 0.9]], [0.0, 0.0], [1.0, 1.0], "one_sample"),
    ([[0.2, 0.3], [0.6, 0.9]], [-1.0, -2.0], [1.0, 1.0], "one_sample"),    # nothing positive
    ([[0.0, 0.0], [0.0, 0.0]], [1.0, 2.0], [1.0, 1.0], "one_sample"),
])
def test_d34_unusable_input_is_landscape_error(coords, exp, ctr, mode):
    channels = (exp,) if ctr is None else (exp, ctr)
    with pytest.raises(LandscapeError):
        rasterise(coords, channels, Settings(resolution=0), mode=mode)


def test_d34_landscape_error_is_a_value_error():
    assert issubclass(LandscapeError, ValueError)


def test_d34_two_points_are_enough():
    land = rasterise([[0.2, 0.3], [0.6, 0.9]], ([1.0, 2.0], [1.0, 1.0]), Settings(resolution=0), mode="two_sample")
    assert np.isfinite(land.plotted).all()


def test_d34_overlap_all_zero_to_is_an_error_not_a_blank_figure():
    # Architecture review M4: an all-zero TO map (e.g. coordinates that put the network off the
    # grid) is a LandscapeError, as for land. landtop itself never produces TO = 0 points.
    with pytest.raises(LandscapeError):
        rasterise([[0.2, 0.3], [0.6, 0.9]], ([0.0, 0.0],), Settings(resolution=0), mode="overlap")


def test_d34_floor_only_grid_is_an_error_not_a_nan_figure():
    # Reported by the Phase 3 test-engineer, fixed (D-34 extended): a clear LandscapeError.
    # contrast 100 (alpha 0.001) and k = 1: no cell lies within alpha of the 3 points, so every
    # cell takes its own floor point (0) and exp/max = 0/0. Reachable from the CLI
    # (--contrast 100 --smoothness 0 on a small network).
    with pytest.raises(LandscapeError, match="contrast"):
        rasterise([[0.21, 0.33], [0.62, 0.91], [0.93, 0.17]], ([1.0, 2.0, 3.0], [1.0, 1.0, 1.0]),
                  Settings(contrast=100, smoothness=0), mode="one_sample")


# ----------------------------------------------------------------------------- D-36
@pytest.mark.parametrize("smoothness, k, halved", [(50, 9, 5), (100, 18, 9), (0, 1, 1), (16.7, 3, 2), (12, 2, 1)])
def test_d36_pairs_once_halves_k_rounding_up(smoothness, k, halved):
    rng = np.random.default_rng(4)
    xy, to = rng.uniform(0.05, 1, (30, 2)), rng.uniform(0.1, 1, 30)
    s = Settings(resolution=0, smoothness=smoothness)
    assert geometry(s).k == k
    once = rasterise(xy, (to,), s, mode="overlap", pairs_once=True)
    assert once.geometry.k == halved == math.ceil(k / 2)
    assert rasterise(xy, (to,), s, mode="overlap").geometry.k == k


def test_d36_pairs_once_equals_plain_run_at_halved_k():
    rng = np.random.default_rng(5)
    xy, to = rng.uniform(0.05, 1, (30, 2)), rng.uniform(0.1, 1, 30)
    once = rasterise(xy, (to,), Settings(resolution=0, smoothness=50), mode="overlap", pairs_once=True)
    plain = rasterise(xy, (to,), Settings(resolution=0, smoothness=30), mode="overlap")    # k = 5
    assert plain.geometry.k == 5
    assert np.array_equal(once.plotted, plain.plotted)


def test_d36_pairs_once_ignored_in_compat_and_outside_overlap():
    xy = np.array([[0.2, 0.3], [0.6, 0.9], [0.9, 0.1]])
    v = np.array([1.0, 2.0, 3.0])
    assert rasterise(xy, (v,), Settings(resolution=0), mode="overlap", pairs_once=True, compat_v1=True).geometry.k == 9
    assert rasterise(xy, (v, v), Settings(resolution=0), mode="two_sample", pairs_once=True).geometry.k == 9


# ----------------------------------------------------------------------------- agreement
@pytest.mark.parametrize("seed, kw", [(8, dict(resolution=0)), (9, dict(resolution=0, smoothness=100)),
                                      (10, dict(resolution=0, smoothness=0, contrast=20))])
def test_default_agrees_with_compat_where_no_fix_applies(seed, kw):
    """Cells whose v1.0 merged point k is not among their true k nearest (no tie within 1e-6 at
    the k-th distance) get the same z in both modes (float32 vs float64 rounding only)."""
    rng = np.random.default_rng(seed)
    n = 22
    # anchors at (0, 0) and (1, 1): with them, v1.0's scaling (largest coordinate value) and the
    # default's (largest range, RULE-020 reviewed 2026-11-28) coincide, so only the k-NN fixes differ
    xy = np.vstack([[[0.0, 0.0], [1.0, 1.0]], rng.uniform(0.05, 0.95, (n - 2, 2))]).astype(np.float32).astype(float)
    exp = rng.integers(1, 200, n).astype(float)
    ctr = rng.integers(1, 200, n).astype(float)
    s = Settings(**kw)
    xy32, pos32, floor, merged = v1_merged(xy, s)
    assert sum(kind == "data" for kind, _ in merged) == n                 # no point dropped (D-32)
    side, k = len(pos32), geometry(s).k
    coords = np.array([xy32[m] if kind == "data" else (pos32[m // side], pos32[m % side])
                       for kind, m in merged], dtype=float)
    default = rasterise(xy, (exp, ctr), s, mode="two_sample")
    compat = rasterise(xy.astype(np.float32), (exp.astype(np.float32), ctr.astype(np.float32)), s,
                       mode="two_sample", compat_v1=True)
    zval = np.array([exp[m] / (exp[m] + ctr[m]) if kind == "data" else 0.0 for kind, m in merged])
    agree = affected = 0
    eps = 1e-6
    for i in range(side):
        for j in range(side):
            d = np.hypot(pos32[i] - coords[:, 0], pos32[j] - coords[:, 1])
            dk = np.sort(d)[k - 1]
            tie = np.abs(d - dk) <= eps
            if d[k] < dk - eps:                      # v1.0's blind spot is a true neighbour
                affected += 1
                continue
            if np.ptp(zval[tie]) > 1e-12:            # the boundary tie carries different values
                continue
            got_d, got_c = default.plotted[i, side - 1 - j], float(compat.plotted[i, side - 1 - j])
            assert got_d == pytest.approx(got_c, abs=2e-6), (i, j)
            agree += 1
    assert agree > 0.8 * side * side      # (k = 1: v1.0's blind spot is a floor point of value 0)


def _bsp(settings):
    g = geometry(settings)
    return g.beta, g.step, g.side


def test_rule020_negative_coordinates_are_fine_with_range_scaling():
    # v1.0 needed a positive coordinate to scale by; scaling by the range does not (2026-11-28)
    land = rasterise([[-0.2, -0.3], [-0.6, 0.0], [-0.4, -0.1]], ([1.0, 2.0, 3.0], [1.0, 1.0, 1.0]),
                     Settings(resolution=0), mode="two_sample")
    assert np.isfinite(land.plotted).all() and land.plotted.max() > 0
