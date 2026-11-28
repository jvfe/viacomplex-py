"""compat_v1 against the 30 recorded v1.0 grids (analysis/viacomplex/oracle/baseline/grid/).

v1.0 gridded the Phase 2 baseline point sets (baseline/land/<case>/points.dat). Fed those float32
points, `rasterise(..., compat_v1=True)` must reproduce every cell of the plotted matrix and of the
control matrix BIT FOR BIT (np.array_equal on float32).

Pins RULE-013..024 together (each variant moves one setting to 0 or 100), plus RULE-064 (the
type3d variant hands the plotter the same grid) and the plotted channel per mode (RULE-024).
"""

from __future__ import annotations

import numpy as np
import pytest

from .conftest import GRID_BASELINE, POINTS_BASELINE, require_file
from ..reference import read_reference
from .helpers import header_field, header_nn, parse_grid_dat, parse_points_dat
from viacomplex.grid import Settings, geometry, rasterise

SUBJECTS = {   # subject: (Phase 2 points case, mode, two_sample flag in the header)
    "land2": ("land_gm_samp2_edgenode", "two_sample", "T"),
    "land1": ("land_gm_samp1_edgenode", "one_sample", "F"),
    "landtop": ("landtop_gm", "overlap", "F"),
}
VARIANTS = {"default": {}, "surface3d": {}}
for _key in ("contrast", "resolution", "zoom", "smoothness"):
    for _v in (0, 100):
        VARIANTS[f"{_key}{_v}"] = {_key: float(_v)}
CASES = [(s, v) for s in SUBJECTS for v in VARIANTS]
assert len(CASES) == 30

_points_cache: dict[str, np.ndarray] = {}


def points(case: str) -> np.ndarray:
    if case not in _points_cache:
        text = require_file(POINTS_BASELINE / case / "points.dat").read_bytes().decode("latin-1")
        _points_cache[case] = parse_points_dat(text)
    return _points_cache[case]


@pytest.mark.parametrize("subject, variant", CASES, ids=[f"{s}_{v}" for s, v in CASES])
def test_rule013_to_024_compat_bit_exact_vs_recorded_grid(subject, variant, equivalence):
    src, mode, two = SUBJECTS[subject]
    header, mat, ctl = parse_grid_dat(
        read_reference(GRID_BASELINE / f"{subject}_{variant}" / "grid.dat").decode("latin-1"))
    p = points(src)
    channels = (p[:, 2],) if mode == "overlap" else (p[:, 2], p[:, 3])
    settings = Settings(**VARIANTS[variant])
    land = rasterise(p[:, :2], channels, settings, mode=mode, compat_v1=True)

    assert header_nn(header) == geometry(settings, compat_v1=True).side == land.geometry.side
    assert header_field(header, "two_sample") == two
    assert land.two_sample == (two == "T")
    assert land.overlap == (mode == "overlap")
    assert land.plotted.dtype == np.float32 and land.control.dtype == np.float32
    assert land.plotted.shape == mat.shape == (land.geometry.side,) * 2
    bad = np.argwhere(land.plotted != mat)
    assert np.array_equal(land.plotted, mat), f"{len(bad)} plotted cells differ, first {bad[:3].tolist()}"
    bad = np.argwhere(land.control != ctl)
    assert np.array_equal(land.control, ctl), f"{len(bad)} control cells differ, first {bad[:3].tolist()}"
    equivalence.record()


def test_rule064_landtop_control_is_the_plotted_grid(equivalence):
    # landdata_top.f90:261 calls landplot(fundo, experimento, experimento)
    header, mat, ctl = parse_grid_dat(
        read_reference(GRID_BASELINE / "landtop_default" / "grid.dat").decode("latin-1"))
    assert np.array_equal(mat, ctl)
    p = points("landtop_gm")
    land = rasterise(p[:, :2], (p[:, 2],), mode="overlap", compat_v1=True)
    assert np.array_equal(land.control, land.plotted)
    equivalence.record()


def test_rule064_surface3d_grid_equals_flat_map_grid(equivalence):
    # the type3d setting only chooses the plotter; the grid is the same
    for subject in SUBJECTS:
        a = parse_grid_dat(read_reference(GRID_BASELINE / f"{subject}_default" / "grid.dat").decode("latin-1"))
        b = parse_grid_dat(read_reference(GRID_BASELINE / f"{subject}_surface3d" / "grid.dat").decode("latin-1"))
        assert header_field(b[0], "kind") == "3d" and header_field(a[0], "kind") == "2d"
        assert np.array_equal(a[1], b[1]) and np.array_equal(a[2], b[2])
    equivalence.record()


def test_rule024_one_sample_control_grid_is_constant_ctr_of_one(equivalence):
    # land1: ctr = 1 for every point (RULE-054), normalised to 1, so the control grid is 1 where
    # only data points are averaged and lower toward the floor
    header, mat, ctl = parse_grid_dat(read_reference(GRID_BASELINE / "land1_default" / "grid.dat").decode("latin-1"))
    assert ctl.max() == np.float32(1.0)
    assert set(np.unique(parse_points_dat(require_file(POINTS_BASELINE / "land_gm_samp1_edgenode" / "points.dat").read_text("latin-1"))[:, 3])) == {np.float32(1)}
    equivalence.record()
