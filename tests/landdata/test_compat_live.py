"""compat_v1 against the LIVE instrumented v1.0 build on small synthetic inputs (dual execution).

Each case writes a tiny Medusa network (and expression file for `land`), runs v1.0 twice:
  1. viacomplex_instr      -> the points v1.0 hands to landdata/landdata_top (points.dat);
  2. viacomplex_instr_grid -> the grid landdata/landdata_top hands to the plotter (grid.dat);
then feeds (1) to `rasterise(..., compat_v1=True)` and requires (2) bit for bit.

Every case also asserts the precondition that makes it interesting (computed with the literal
references in helpers.py), so a case that silently stopped exercising its branch would fail.
All grids are 30x30 (resolution 0) unless the case is about the settings; a run takes < 1 s.
"""

from __future__ import annotations

import numpy as np
import pytest

from .helpers import (expr_text, header_field, header_nn, medusa_text, parse_grid_dat, parse_points_dat,
                     ref_assemble_v1, ref_floor_mask, ref_normalise_coords, ref_positions, write)
from viacomplex.grid import Settings, geometry, rasterise

GRID_KEYS = ("contrast", "resolution", "zoom", "smoothness")

# negative x: x' = x + 0.125, so A and B fall left of the first column and C right of the last
NEGX_NODES = [("A", -0.25, 0.2), ("B", -0.25, 0.7), ("C", 1, 1), ("D", 0.5, 0.5), ("E", 0.3, 0)]
NEGX_EDGES = [("A", "D"), ("B", "D"), ("C", "D"), ("E", "D")]
NEGX_ROWS = [("p1", "A", 1, 3), ("p2", "B", 9, 1), ("p3", "C", 5, 5), ("p4", "D", 2, 6), ("p5", "E", 7, 2)]
# unit square: normalisation is the identity, x' = 0 equals the first grid position exactly
SQ_NODES = [("A", 0, 0), ("B", 1, 0), ("C", 0, 1), ("D", 1, 1)]
SQ_EDGES = [("A", "B"), ("B", "D"), ("D", "C"), ("C", "A")]
SQ_ROWS = [("p1", "A", 1, 2), ("p2", "B", 3, 1), ("p3", "C", 2, 2), ("p4", "D", 5, 1)]


def random_case(seed: int, n: int = 10, p: float = 0.35):
    rng = np.random.default_rng(seed)
    nodes = [(f"G{i}", round(float(rng.uniform(0.05, 1)), 3), round(float(rng.uniform(0.05, 1)), 3)) for i in range(n)]
    edges = [(f"G{i}", f"G{j}") for i in range(n) for j in range(i + 1, n) if rng.random() < p]
    rows = [(f"pr{i}", f"G{i}", int(rng.integers(1, 500)), int(rng.integers(1, 500))) for i in range(n)]
    return nodes, edges, rows


def run_land_case(oracle, tmp_path, nodes, edges, rows, samples, settings, build="edgenode"):
    net = write(tmp_path / "net.dat", medusa_text(edges, nodes))
    expr = write(tmp_path / "expr.dat", expr_text([r[:3] if samples == 1 else r for r in rows], samples))
    pr = oracle.run_land(expr, net, samp=samples, build=build)
    assert pr.points_text is not None, f"v1.0 wrote no points:\n{pr.console[-800:]}"
    gr = oracle.run_grid("land expr.dat net.dat", {"expr.dat": expr, "net.dat": net},
                         {"samp": samples, "build": build, **settings})
    assert gr.grid_text is not None, f"v1.0 wrote no grid:\n{gr.console[-800:]}"
    pts = parse_points_dat(pr.points_text)
    s = Settings(**{k: float(v) for k, v in settings.items() if k in GRID_KEYS})
    mode = "two_sample" if samples == 2 else "one_sample"
    land = rasterise(pts[:, :2], (pts[:, 2], pts[:, 3]), s, mode=mode, compat_v1=True)
    return pts, parse_grid_dat(gr.grid_text), land, s


def run_landtop_case(oracle, tmp_path, nodes, edges, settings):
    net = write(tmp_path / "net.dat", medusa_text(edges, nodes))
    pr = oracle.run_landtop(net)
    assert pr.points_text is not None, f"v1.0 wrote no points:\n{pr.console[-800:]}"
    gr = oracle.run_grid("landtop net.dat", {"net.dat": net}, settings)
    assert gr.grid_text is not None, f"v1.0 wrote no grid:\n{gr.console[-800:]}"
    pts = parse_points_dat(pr.points_text)
    s = Settings(**{k: float(v) for k, v in settings.items() if k in GRID_KEYS})
    land = rasterise(pts[:, :2], (pts[:, 2],), s, mode="overlap", compat_v1=True)
    return pts, parse_grid_dat(gr.grid_text), land, s


def assert_bit_exact(grid, land, *, nan_ok: bool = False):
    header, mat, ctl = grid
    assert header_nn(header) == land.geometry.side
    assert land.plotted.shape == mat.shape
    assert np.array_equal(land.plotted, mat, equal_nan=nan_ok), \
        f"{int((land.plotted != mat).sum())} plotted cells differ"
    assert np.array_equal(land.control, ctl, equal_nan=nan_ok), \
        f"{int((land.control != ctl).sum())} control cells differ"


def v1_layout(pts, s):
    """(normalised float32 coords, float32 positions, floor mask, merged list) as v1.0 builds them."""
    geo = geometry(s, compat_v1=True)
    xy = ref_normalise_coords(pts[:, :2], np.float32)
    pos = ref_positions(geo.beta, geo.step, geo.side, np.float32)
    floor = ref_floor_mask(xy, pos, geo.alpha, geo.diagonal)
    return xy, pos, floor, ref_assemble_v1(xy, floor, pos)


# ----------------------------------------------------------------------------- land, two-sample
def test_rule022_point_past_last_column_is_dropped_by_v1(oracle, tmp_path, equivalence):
    st = {"resolution": 0, "smoothness": 0}
    pts, grid, land, s = run_land_case(oracle, tmp_path, NEGX_NODES, NEGX_EDGES, NEGX_ROWS, 2, st)
    xy, pos, floor, merged = v1_layout(pts, s)
    dropped = set(range(len(pts))) - {m for kind, m in merged if kind == "data"}
    assert dropped and all(xy[m, 0] >= pos[-1] for m in dropped)       # precondition: C at x' = 1.125
    assert land.geometry.k == 1
    assert_bit_exact(grid, land)
    equivalence.record()


def test_rule022_points_left_of_first_column_inserted_first(oracle, tmp_path, equivalence):
    st = {"resolution": 0, "smoothness": 0}
    pts, grid, land, s = run_land_case(oracle, tmp_path, NEGX_NODES, NEGX_EDGES, NEGX_ROWS, 2, st)
    xy, pos, floor, merged = v1_layout(pts, s)
    left = [m for m in range(len(pts)) if xy[m, 0] < pos[0]]
    assert left and [m for _, m in merged[:len(left)]] == left            # input order, before any floor
    assert_bit_exact(grid, land)
    equivalence.record()


def test_rule016_rule023_k18_smoothness100(oracle, tmp_path, equivalence):
    pts, grid, land, s = run_land_case(oracle, tmp_path, NEGX_NODES, NEGX_EDGES, NEGX_ROWS, 2,
                                       {"resolution": 0, "smoothness": 100})
    assert land.geometry.k == 18
    assert_bit_exact(grid, land)
    equivalence.record()


@pytest.mark.parametrize("seed", [3, 11])
@pytest.mark.parametrize("smoothness, k", [(0, 1), (5, 1), (100, 18), (50, 9)])
def test_rule016_rule023_random_network_k(oracle, tmp_path, equivalence, seed, smoothness, k):
    nodes, edges, rows = random_case(seed)
    pts, grid, land, s = run_land_case(oracle, tmp_path, nodes, edges, rows, 2,
                                       {"resolution": 0, "smoothness": smoothness})
    assert land.geometry.k == k
    assert_bit_exact(grid, land)
    equivalence.record()


def test_rule022_rule023_lattice_ties_unit_square_zoom100(oracle, tmp_path, equivalence):
    # zoom 100: beta = 0, so x' = 0 coincides with the first grid column; v1.0's second insertion
    # branch (x == column x and y < row y) and lattice-distance ties decide the merged order
    st = {"resolution": 0, "zoom": 100}
    pts, grid, land, s = run_land_case(oracle, tmp_path, SQ_NODES, SQ_EDGES, SQ_ROWS, 2, st)
    xy, pos, floor, merged = v1_layout(pts, s)
    assert np.any(xy[:, 0] == pos[0]) and np.any(np.isin(xy[:, 1], pos))   # on the lattice exactly
    assert_bit_exact(grid, land)
    equivalence.record()


@pytest.mark.parametrize("smoothness, k", [(12, 2), (17, 3)])
def test_rule022_equal_x_point_waits_for_the_first_row_above_it(oracle, tmp_path, equivalence, smoothness, k):
    # resolution 1.5 + zoom 100: side 33, positions k/32 exactly. F = (0, 2/32) lies ON the first
    # column and ON row 2; E = (0, 2.5/32) is listed before it. v1.0 (line 229: y .lt. p) inserts F
    # only at row 3, after E; with `.le.` F would come first. With k = 2 or 3 the point v1.0 can
    # never choose (merged index k) is then a different one, so the grid pins the strict test.
    nodes = SQ_NODES + [("E", 0, 0.078125), ("F", 0, 0.0625)]
    edges = SQ_EDGES + [("E", "F"), ("F", "A")]
    rows = SQ_ROWS + [("p5", "E", 7, 1), ("p6", "F", 1, 7)]
    st = {"resolution": 1.5, "zoom": 100, "contrast": 90, "smoothness": smoothness}
    pts, grid, land, s = run_land_case(oracle, tmp_path, nodes, edges, rows, 2, st, build="node")
    assert [tuple(p) for p in pts[:, :2].tolist()] == [(x, y) for _, x, y in nodes]   # node order
    xy, pos, floor, merged = v1_layout(pts, s)
    loose = ref_assemble_v1(xy, floor, pos, strict=False)
    assert land.geometry.k == k and merged[k] != loose[k] and {merged[k], loose[k]} == {("data", 4), ("data", 5)}
    assert_bit_exact(grid, land)
    equivalence.record()


@pytest.mark.parametrize("smoothness", [0, 12, 50])
def test_rule023_lattice_ties_unit_square_zoom50(oracle, tmp_path, equivalence, smoothness):
    pts, grid, land, s = run_land_case(oracle, tmp_path, SQ_NODES, SQ_EDGES, SQ_ROWS, 2,
                                       {"resolution": 0, "smoothness": smoothness})
    assert_bit_exact(grid, land)
    equivalence.record()


def test_rule018_zero_sum_gives_z0_and_equal_signals_give_half(oracle, tmp_path, equivalence):
    rows = [("p1", "A", 0, 0), ("p2", "B", 40, 40), ("p3", "C", 5, 5), ("p4", "D", 30, 10), ("p5", "E", 7, 2)]
    pts, grid, land, s = run_land_case(oracle, tmp_path, NEGX_NODES, NEGX_EDGES, rows, 2,
                                       {"resolution": 0, "smoothness": 0})
    assert np.any((pts[:, 2] + pts[:, 3]) == 0)                         # precondition
    assert_bit_exact(grid, land)
    equivalence.record()


# ----------------------------------------------------------------------------- land, one-sample
@pytest.mark.parametrize("smoothness", [0, 50, 100])
def test_rule024_rule054_one_sample_plots_normalised_exp(oracle, tmp_path, equivalence, smoothness):
    nodes, edges, rows = random_case(5)
    pts, grid, land, s = run_land_case(oracle, tmp_path, nodes, edges, rows, 1,
                                       {"resolution": 0, "smoothness": smoothness})
    assert header_field(grid[0], "two_sample") == "F" and not land.two_sample
    assert set(pts[:, 3].tolist()) == {1.0}                             # ctr fixed at 1
    assert_bit_exact(grid, land)
    equivalence.record()


# ----------------------------------------------------------------------------- settings
def test_rule014_fractional_settings_float32_side_37(oracle, tmp_path, equivalence):
    st = {"resolution": 3.333333, "contrast": 33.3, "zoom": 12.5, "smoothness": 33.3}
    pts, grid, land, s = run_land_case(oracle, tmp_path, NEGX_NODES, NEGX_EDGES, NEGX_ROWS, 2, st)
    assert header_nn(grid[0]) == 37                 # v1.0 REAL: int(3.333333/100*210+30) = 37
    assert geometry(s).side == 37                   # default mode now maps settings like v1.0 (D-39)
    assert_bit_exact(grid, land)
    equivalence.record()


def test_rule013_rule015_contrast100_zoom0(oracle, tmp_path, equivalence):
    nodes, edges, rows = random_case(7)
    pts, grid, land, s = run_land_case(oracle, tmp_path, nodes, edges, rows, 2,
                                       {"resolution": 0, "contrast": 100, "zoom": 0})
    assert_bit_exact(grid, land)
    equivalence.record()


# ----------------------------------------------------------------------------- landtop
TRIANGLE_PENDANT = ([("A", 0.1, 0.2), ("B", 0.6, 0.1), ("C", 0.4, 0.8), ("D", 0.95, 0.9)],
                    [("A", "B"), ("B", "C"), ("C", "A"), ("C", "D")])
K5 = ([(f"N{i}", round(0.5 + 0.4 * np.cos(i * 1.2566), 4), round(0.5 + 0.4 * np.sin(i * 1.2566), 4)) for i in range(5)],
      [(f"N{i}", f"N{j}") for i in range(5) for j in range(i + 1, 5)])


@pytest.mark.parametrize("net", ["triangle_pendant", "k5", "random12"])
@pytest.mark.parametrize("smoothness", [0, 50, 100])
def test_rule023_rule064_landtop_small_network(oracle, tmp_path, equivalence, net, smoothness):
    if net == "random12":
        nodes, edges, _ = random_case(21, n=12, p=0.3)
    else:
        nodes, edges = {"triangle_pendant": TRIANGLE_PENDANT, "k5": K5}[net]
    pts, grid, land, s = run_landtop_case(oracle, tmp_path, nodes, edges,
                                          {"resolution": 0, "smoothness": smoothness})
    assert land.overlap and not land.two_sample
    assert np.array_equal(grid[1], grid[2])         # landplot(fundo, experimento, experimento)
    assert_bit_exact(grid, land)
    equivalence.record()


# ----------------------------------------------------------------------------- legacy facts
def test_rule019_legacy_fact_all_zero_signal_gives_nan_grid(oracle, tmp_path, equivalence):
    # v1.0 divides by a maximum of 0: every cell (floor included, after the final 0/NaN division)
    # is NaN. compat reproduces it; default mode refuses (D-34, test_default_fixes.py).
    rows = [("p1", "A", 0, 0), ("p2", "B", 0, 0), ("p3", "C", 0, 0), ("p4", "D", 0, 0)]
    pts, grid, land, s = run_land_case(oracle, tmp_path, SQ_NODES, SQ_EDGES, rows, 1, {"resolution": 0})
    assert np.isnan(grid[1]).all()
    assert_bit_exact(grid, land, nan_ok=True)
    equivalence.record()
