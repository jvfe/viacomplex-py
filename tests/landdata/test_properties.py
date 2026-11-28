"""Properties of the rasteriser that hold for any input (default mode unless stated).

RULE-018 z = exp/(exp+ctr) | RULE-019 0.05-1 signal | RULE-020 scale by the largest coordinate |
RULE-021 floor beyond alpha | RULE-023 k-NN mean | RULE-024 shape, y flip, plotted channel.
"""

from __future__ import annotations

import numpy as np
import pytest

from .helpers import (flip, ref_default, ref_geometry64, ref_normalise_coords, ref_normalise_coords_range,
                     ref_positions)
from viacomplex.grid import Landscape, Settings, geometry, rasterise

RES0 = Settings(resolution=0)


def cloud(seed, n=40, lo=0.05, hi=1.0):
    rng = np.random.default_rng(seed)
    return rng.uniform(lo, hi, (n, 2)), rng.uniform(1, 100, n), rng.uniform(1, 100, n)


# ----------------------------------------------------------------------------- RULE-018
@pytest.mark.parametrize("smoothness, k", [(0, 1), (50, 9), (100, 18)])
def test_rule018_equal_signals_give_half_and_floor_blends_toward_zero(smoothness, k):
    xy, exp, _ = cloud(1, n=300, lo=0.3, hi=0.7)      # dense: some cells see only data points
    land = rasterise(xy, (exp, exp), Settings(resolution=0, smoothness=smoothness), mode="two_sample")
    z = np.asarray(land.plotted)
    assert z.max() == pytest.approx(0.5, abs=1e-15)
    assert z.min() == 0.0
    # each cell averages k values that are 0.5 (data) or 0 (floor): a multiple of 0.5/k
    np.testing.assert_allclose(z * 2 * k, np.round(z * 2 * k), atol=1e-9)


def test_rule018_k1_cells_take_exact_z_of_nearest_point():
    xy = np.array([[0.2, 0.3], [0.7, 0.8], [0.5, 0.1]])
    exp, ctr = np.array([300.0, 1.0, 5.0]), np.array([100.0, 3.0, 5.0])    # z = .75, .25, .5
    land = rasterise(xy, (exp, ctr), Settings(resolution=0, smoothness=0, contrast=0), mode="two_sample")
    assert set(np.unique(land.plotted).tolist()) == {0.0, 0.25, 0.5, 0.75}


def test_rule018_zero_sum_point_is_z0():
    xy = np.array([[0.2, 0.3], [0.7, 0.8], [0.5, 0.1]])
    land = rasterise(xy, ([0.0, 2.0, 2.0], [0.0, 2.0, 2.0]), Settings(resolution=0, smoothness=0, contrast=0),
                     mode="two_sample")
    assert set(np.unique(land.plotted).tolist()) == {0.0, 0.5}


# ----------------------------------------------------------------------------- RULE-019 / 024
@pytest.mark.parametrize("compat", [False, True])
def test_rule019_rule024_one_sample_plotted_is_normalised_exp(compat):
    xy, exp, _ = cloud(2)
    dt = np.float32 if compat else float
    land = rasterise(xy.astype(dt), (exp.astype(dt), np.ones(len(exp), dt)), RES0, mode="one_sample", compat_v1=compat)
    assert np.asarray(land.plotted).min() == 0.0
    assert np.asarray(land.plotted).max() == pytest.approx(1.0, abs=1e-6)
    assert not land.two_sample and not land.overlap


def test_rule024_two_sample_z_not_rescaled():
    xy, exp, ctr = cloud(3)
    exp = exp * 0.1                       # every z well below 0.5
    land = rasterise(xy, (exp, ctr), RES0, mode="two_sample")
    assert np.asarray(land.plotted).max() < 0.5
    assert np.asarray(land.control).max() == pytest.approx(1.0, abs=1e-15)   # ctr is rescaled


def test_rule024_overlap_values_not_rescaled_and_control_is_plotted():
    xy, _, _ = cloud(4, n=300, lo=0.3, hi=0.7)
    to = np.full(len(xy), 0.25)
    land = rasterise(xy, (to,), RES0, mode="overlap")
    assert np.asarray(land.plotted).max() == 0.25
    assert np.array_equal(land.control, land.plotted)
    assert land.overlap and not land.two_sample


# ----------------------------------------------------------------------------- RULE-021
def test_rule021_floor_is_zero_far_from_the_data():
    # A thin vertical strip: with range scaling (RULE-020, 2026-11-28) it spans y' in [0, 1] at
    # x' ~ 0.5 and is only 0.02 wide; cells more than 0.3 from x' = 0.5 see only floor points,
    # in every channel and mode.
    rng = np.random.default_rng(6)
    xy = np.column_stack([rng.uniform(0.49, 0.51, 30), rng.uniform(0.0, 1.0, 30)])
    exp, ctr = rng.uniform(1, 9, 30), rng.uniform(1, 9, 30)
    s = Settings(resolution=0, smoothness=100)
    geo = geometry(s)
    pos = ref_positions(geo.beta, geo.step, geo.side)
    gx, _ = np.meshgrid(pos, pos[::-1], indexing="ij")
    far = np.abs(gx - 0.5) > 0.3
    assert far.sum() > 0.3 * far.size
    for mode, ch in (("two_sample", (exp, ctr)), ("one_sample", (exp, np.ones(30))), ("overlap", (exp,))):
        land = rasterise(xy, ch, s, mode=mode)
        assert not np.asarray(land.plotted)[far].any(), mode
        assert not np.asarray(land.control)[far].any(), mode


def test_rule021_k1_cell_beyond_alpha_is_floor_zero():
    # beyond alpha a cell is a floor point itself (distance 0), so with k = 1 it is 0. Within
    # alpha it is not floor, but a floor neighbour one step away may still be its nearest point.
    xy, exp, ctr = cloud(7, n=30)
    s = Settings(resolution=0, smoothness=0)
    land = rasterise(xy, (exp, ctr), s, mode="two_sample")
    g = ref_geometry64(resolution=0, smoothness=0)
    pos = ref_positions(g["beta"], g["step"], g["side"])
    nxy = ref_normalise_coords_range(xy)   # default mode: scale by the range (RULE-020, 2026-11-28)
    gx, gy = np.meshgrid(pos, pos, indexing="ij")
    near = np.sqrt((gx[..., None] - nxy[:, 0]) ** 2 + (gy[..., None] - nxy[:, 1]) ** 2).min(axis=2)
    clear = np.abs(near - g["alpha"]) > 1e-9
    nonzero = flip(np.asarray(land.plotted)) > 0
    assert not nonzero[clear & (near > g["alpha"])].any()
    assert nonzero.any() and not nonzero.all()
    assert (near[nonzero] <= g["alpha"]).all()


def test_rule021_distance_exactly_alpha_is_not_floor():
    # contrast 69: alpha = 0.031000000000000014, just under the step 1/32 (resolution 1.5, zoom
    # 100: positions k/32 exactly; unit-square corners make the normalisation the identity).
    # D sits exactly alpha right of cell (1, 16): that cell is NOT floor, so with k = 1 its nearest
    # point is D (floor neighbours are a full step away) and it shows z_D.
    s = Settings(contrast=69, resolution=1.5, zoom=100, smoothness=0)
    geo = geometry(s)
    assert geo.step == 1 / 32 and geo.alpha < geo.step and geo.k == 1
    dx = 1 / 32 + geo.alpha
    assert dx - 1 / 32 == geo.alpha                       # the distance is exactly alpha
    xy = np.array([[0, 0], [1, 0], [0, 1], [1, 1], [dx, 0.5]])
    land = rasterise(xy, ([1.0, 1, 1, 1, 3], [1.0, 1, 1, 1, 1]), s, mode="two_sample")
    assert land.plotted[1, 32 - 16] == 0.75


# ----------------------------------------------------------------------------- RULE-024 shape / flip
@pytest.mark.parametrize("resolution, side", [(0, 30), (10, 51), (25, 82)])
@pytest.mark.parametrize("compat", [False, True])
def test_rule014_rule024_grid_is_side_by_side(resolution, side, compat):
    xy, exp, ctr = cloud(8, n=15)
    land = rasterise(xy, (exp, ctr), Settings(resolution=resolution), mode="two_sample", compat_v1=compat)
    assert land.plotted.shape == land.control.shape == (side, side)
    assert land.geometry.side == side
    assert land.plotted.dtype == (np.float32 if compat else np.float64)


def test_rule024_y_is_flipped():
    # high values on top (large y), low values at the bottom: after the flip the top is small j
    xy = np.array([[0.1, 1.0], [0.5, 1.0], [0.9, 1.0], [0.1, 0.0], [0.5, 0.0], [0.9, 0.0]])
    exp = np.array([9.0, 9, 9, 1, 1, 1])
    ctr = np.array([1.0, 1, 1, 9, 9, 9])          # z = 0.9 on top, 0.1 at the bottom
    land = rasterise(xy, (exp, ctr), Settings(resolution=0, smoothness=0), mode="two_sample")
    z = np.asarray(land.plotted)
    side = land.geometry.side
    hi_j = np.nonzero(np.isclose(z, 0.9))[1]
    lo_j = np.nonzero(np.isclose(z, 0.1))[1]
    assert len(hi_j) and len(lo_j)
    assert hi_j.max() < side / 2 < lo_j.min()


def test_rule024_k1_point_value_lands_at_flipped_cell():
    xy = np.array([[0.2, 0.25], [0.8, 0.9], [0.5, 0.6]])
    exp, ctr = np.array([3.0, 1.0, 1.0]), np.array([1.0, 1.0, 3.0])
    land = rasterise(xy, (exp, ctr), Settings(resolution=0, smoothness=0, contrast=0), mode="two_sample")
    g = ref_geometry64(resolution=0)
    pos = ref_positions(g["beta"], g["step"], g["side"])
    nxy = ref_normalise_coords_range(xy)   # default mode: scale by the range (RULE-020, 2026-11-28)
    i, j = int(np.argmin(np.abs(pos - nxy[0, 0]))), int(np.argmin(np.abs(pos - nxy[0, 1])))
    assert land.plotted[i, g["side"] - 1 - j] == 0.75


# ----------------------------------------------------------------------------- RULE-023
@pytest.mark.parametrize("mode, value, want", [("overlap", 0.25, 0.25), ("one_sample", 7.0, 1.0)])
def test_rule023_repeated_value_is_constant_inside_network(mode, value, want):
    # cells whose k nearest points are all data points carry exactly the repeated value
    rng = np.random.default_rng(9)
    xy = rng.uniform(0.3, 0.7, (300, 2))
    v = np.full(300, value)
    ch = (v,) if mode == "overlap" else (v, np.ones(300))
    kw = dict(resolution=0)
    land = rasterise(xy, ch, Settings(**kw), mode=mode)
    _, _, nfloor, *_ = ref_default(xy, ch, mode, **kw)
    inside = flip(nfloor == 0)
    assert inside.sum() > 50
    assert np.all(np.asarray(land.plotted)[inside] == want)
    assert np.all(np.asarray(land.plotted)[~inside] < want)


# ----------------------------------------------------------------------------- RULE-020 / D-35
@pytest.mark.parametrize("compat", [False, True])
def test_rule020_scaling_all_coordinates_changes_nothing(compat):
    # divide by the largest coordinate value: a power-of-two scale is exact, so grids are identical
    xy, exp, ctr = cloud(10, n=20)
    dt = np.float32 if compat else float
    a = rasterise(xy.astype(dt), (exp.astype(dt), ctr.astype(dt)), RES0, mode="two_sample", compat_v1=compat)
    b = rasterise((xy * 4).astype(dt), (exp.astype(dt), ctr.astype(dt)), RES0, mode="two_sample", compat_v1=compat)
    assert np.array_equal(a.plotted, b.plotted) and np.array_equal(a.control, b.control)


def test_rule020_default_scales_by_the_range_shift_and_scale_invariant():
    # RULE-020 reviewed 2026-11-28 ("scale by the range"): translating or uniformly scaling the
    # coordinates leaves the landscape unchanged (v1.0, kept in compat mode, shrank a shifted network)
    xy, exp, ctr = cloud(11, n=20)
    s = Settings(resolution=0, smoothness=0)
    a = rasterise(xy, (exp, ctr), s, mode="two_sample")
    for moved in (xy + 1, xy * 300 + 166, xy - 5):
        b = rasterise(moved, (exp, ctr), s, mode="two_sample")
        assert np.allclose(a.plotted, b.plotted, atol=1e-12)


def test_rule020_compat_keeps_v1_scaling_by_the_largest_value():
    xy, exp, ctr = cloud(11, n=20)
    s = Settings(resolution=0, smoothness=0)
    f = lambda c: rasterise(c.astype(np.float32), (exp.astype(np.float32), ctr.astype(np.float32)), s,
                            mode="two_sample", compat_v1=True)
    assert (np.asarray(f(xy + 1).plotted) > 0).sum() < (np.asarray(f(xy).plotted) > 0).sum()


# ----------------------------------------------------------------------------- API
def test_landscape_arrays_are_read_only():
    xy, exp, ctr = cloud(12, n=10)
    land = rasterise(xy, (exp, ctr), RES0, mode="two_sample")
    assert isinstance(land, Landscape)
    with pytest.raises(ValueError):
        land.plotted[0, 0] = 1.0
    with pytest.raises(ValueError):
        land.control[0, 0] = 1.0


@pytest.mark.parametrize("compat", [False, True])
def test_rule019_caller_arrays_are_not_changed(compat):
    # v1.0 normalised sig_exp/sig_crt and coord in place (landdata.f90:126-159); the port must not
    xy, exp, ctr = cloud(13, n=10)
    dt = np.float32 if compat else float
    xy, exp, ctr = xy.astype(dt), exp.astype(dt), ctr.astype(dt)
    keep = xy.copy(), exp.copy(), ctr.copy()
    rasterise(xy, (exp, ctr), RES0, mode="two_sample", compat_v1=compat)
    assert all(np.array_equal(a, b) for a, b in zip((xy, exp, ctr), keep))


def test_unknown_mode_is_value_error():
    with pytest.raises(ValueError):
        rasterise([[0.1, 0.2], [0.3, 0.4]], ([1.0, 1.0], [1.0, 1.0]), RES0, mode="three_sample")


def test_landscape_geometry_is_the_settings_geometry():
    xy, exp, ctr = cloud(14, n=10)
    s = Settings(contrast=30, resolution=5, zoom=70, smoothness=40)
    assert rasterise(xy, (exp, ctr), s, mode="two_sample").geometry == geometry(s)
    assert rasterise(xy.astype(np.float32), (exp.astype(np.float32), ctr.astype(np.float32)), s,
                     mode="two_sample", compat_v1=True).geometry == geometry(s, compat_v1=True)


def test_inputs_accept_plain_lists_but_validate_shapes():
    # Architecture review M3: plain lists work; flat or mismatched inputs are errors, not reshaped.
    rasterise([[0.1, 0.2], [0.8, 0.9]], ([1.0, 2.0], [2.0, 1.0]), RES0, mode="two_sample")
    for coords, chans, mode in [([0.1, 0.2, 0.8, 0.9], ([1.0, 2.0], [2.0, 1.0]), "two_sample"),
                                ([[0.1, 0.2], [0.8, 0.9]], ([1.0, 2.0, 3.0], [2.0, 1.0, 1.0]), "two_sample"),
                                ([[0.1, 0.2], [0.8, 0.9]], ([1.0, 2.0],), "two_sample")]:
        with pytest.raises(ValueError):
            rasterise(coords, chans, RES0, mode=mode)
    with pytest.raises(ValueError):
        Settings(contrast=float("nan"))
