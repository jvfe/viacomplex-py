"""Regressions for the Phase 3 architecture review (rasteriser side)."""
from __future__ import annotations

import time

import numpy as np
import pytest

from viacomplex.grid import LandscapeError, Settings, rasterise, rasterise_blocks


def _cloud(n, seed=0):
    rng = np.random.default_rng(seed)
    return rng.uniform(0.05, 1, (n, 2)), rng.uniform(0.1, 1, n)


@pytest.mark.parametrize("block", [1, 7, 50, 400])
def test_h2_streamed_blocks_equal_one_block(block):
    xy, v = _cloud(400)
    one = rasterise(xy, (v,), Settings(resolution=10), mode="overlap", pairs_once=True)
    blocks = lambda: ((xy[s:s + block], (v[s:s + block],)) for s in range(0, len(xy), block))
    many = rasterise_blocks(blocks, Settings(resolution=10), mode="overlap", pairs_once=True)
    assert np.array_equal(one.plotted, many.plotted)


def test_h2_ties_across_blocks_resolve_by_input_order():
    # a lattice of duplicated points: long exact ties at every cell, spread over many blocks
    g = np.linspace(0.1, 0.9, 9)
    xy = np.array([(x, y) for x in g for y in g for _ in range(3)])
    v = np.arange(len(xy), dtype=float) + 1
    one = rasterise(xy, (v,), Settings(resolution=5, smoothness=100), mode="overlap")
    blocks = lambda: ((xy[s:s + 10], (v[s:s + 10],)) for s in range(0, len(xy), 10))
    many = rasterise_blocks(blocks, Settings(resolution=5, smoothness=100), mode="overlap")
    assert np.array_equal(one.plotted, many.plotted)


def test_h1_million_points_on_the_largest_grid_is_fast():
    def blocks():
        r = np.random.default_rng(1)
        for _ in range(5):
            yield r.uniform(0.05, 1, (200_000, 2)), (r.uniform(0.1, 1, 200_000),)
    t = time.time()
    land = rasterise_blocks(blocks, Settings(resolution=100), mode="overlap", pairs_once=True)
    assert land.plotted.shape == (240, 240) and time.time() - t < 30


def test_m7_huge_finite_coordinates_do_not_overflow():
    xy = np.array([[1e308, 1.7e308], [1.6e308, 1e308], [1.2e308, 1.3e308]])
    land = rasterise(xy, ([1.0, 2.0, 3.0], [1.0, 1.0, 1.0]), Settings(resolution=0), mode="two_sample")
    assert np.isfinite(land.plotted).all()


def test_l1_non_finite_signal_is_a_clear_error():
    with pytest.raises(LandscapeError, match="finite"):
        rasterise([[0.1, 0.1], [0.9, 0.9]], ([1.0, np.inf], [1.0, 1.0]), mode="two_sample")
