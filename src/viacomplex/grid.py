"""Landscape rasteriser: turn a point set into the square grid that is plotted (Phase 3).

One rasteriser serves `land` (channels z, exp, ctr) and `landtop` (one channel, TO); v1.0 had two
copies (landdata.f90, landdata_top.f90). Rules:
  RULE-013 contrast → floor radius alpha      RULE-019 exp/ctr normalised to 0.05–1
  RULE-014 resolution → grid side 30–240      RULE-020 coordinates scaled and centred
  RULE-015 zoom → grid origin beta            RULE-021 floor mask
  RULE-016 smoothness → k neighbours          RULE-022 point-set assembly
  RULE-017 grid side, step, diagonal          RULE-023 k-nearest-neighbour fill (Q2l)
  RULE-018 z = exp/(exp+ctr)                   RULE-024 final normalisation, y flip, channel

Default mode fixes (brief Q2l, Q5 "all clear bugs"): an exact k-nearest mean (v1.0 never let one
point be chosen: index k of the merged list), every data point kept (v1.0 dropped points at or past
the last grid column), and true maxima in the final normalisation (v1.0 skipped column 1 of rows
2+). compat_v1 reproduces v1.0 bit for bit in 32-bit floats, including the order in which it
accumulates grid positions, which decides ties on the regular lattice.
"""

from __future__ import annotations

import math
from collections.abc import Callable, Iterable, Sequence
from dataclasses import dataclass, replace

import numpy as np
from scipy.spatial import cKDTree


class LandscapeError(ValueError):
    """The point set cannot be turned into a landscape (e.g. too few points, no positive signal)."""


SCALES = ("range", "v1")


@dataclass(frozen=True)
class Settings:
    """The four landscape settings, each on v1.0's 0–100 scale (RULE-039 defaults)."""

    contrast: float = 50.0
    resolution: float = 25.0
    zoom: float = 50.0
    smoothness: float = 50.0
    scale: str = "range"   # coordinate scaling (new in v2): "range" (RULE-020) or "v1" (v1.0's)

    def __post_init__(self) -> None:
        if self.scale not in SCALES:
            raise ValueError(f"scale must be one of {', '.join(SCALES)}")
        # Values outside 0–100 are clamped by RULE-013 to RULE-016; NaN/inf are meaningless.
        for name in ("contrast", "resolution", "zoom", "smoothness"):
            if not math.isfinite(float(getattr(self, name))):
                raise ValueError(f"{name} must be a finite number")


@dataclass(frozen=True)
class GridGeometry:
    """RULE-013 to RULE-017, derived from Settings."""

    alpha: float      # floor radius
    side: int         # grid side (v1.0 `fundo`)
    beta: float       # grid origin (both axes)
    k: int            # neighbours averaged per cell (v1.0 `suaviz`)
    extent: float     # side length of the grid square (v1.0 `b`)
    diagonal: float   # largest distance in the grid (v1.0 `gama`)
    step: float       # spacing of grid positions (v1.0 `increase`)


@dataclass(frozen=True, eq=False)   # ndarray fields
class Landscape:
    """Grids as the plotter receives them: [i, j] with i along x and j along y, y flipped as in
    v1.0 (RULE-024). `plotted` is z (two-sample), normalised exp (one-sample) or TO (landtop)."""

    plotted: np.ndarray
    control: np.ndarray          # the normalised control grid (= plotted for landtop)
    geometry: GridGeometry
    two_sample: bool
    overlap: bool

    def __post_init__(self) -> None:
        for a in (self.plotted, self.control):
            a.flags.writeable = False


# --------------------------------------------------------------------------- settings
def geometry(settings: Settings, *, compat_v1: bool = False) -> GridGeometry:
    """The integer results (grid side, k) always follow v1.0's 32-bit arithmetic, so a setting maps
    to the same grid as in v1.0 even when (r/100)*210+30 lands next to an integer (e.g. resolution
    3.333333 gives 37, where 64-bit arithmetic gives 36; D-39). The real-valued parameters use
    32-bit arithmetic only in compat mode."""
    f = np.float32 if compat_v1 else float   # v1.0 computes these in REAL (32-bit)
    f32 = np.float32

    def clamp(v, lo, hi):
        return min(max(f(v), f(lo)), f(hi))

    c = f(settings.contrast)
    c = f(99) if c >= 100 else (f(0) if c <= 0 else c)              # RULE-013
    alpha = f(0.1) - f(0.1) * (c / f(100))
    r = min(max(f32(settings.resolution), f32(0)), f32(100))
    side = int(r / f32(100) * f32(210) + f32(30))                                 # RULE-014
    beta = f(0.2) * (clamp(settings.zoom, 0, 100) / f(100)) - f(0.2)            # RULE-015
    s = f32(settings.smoothness)
    s = f32(1) if s <= 0 else (f32(100) if s > 100 else s)          # RULE-016
    k = max(int(s / f32(100) * f32(18)), 1)
    absb = (beta * beta) ** f(0.5)                                  # RULE-017
    extent = f(1) + absb - beta
    diagonal = (extent ** 2 + extent ** 2) ** f(0.5)
    step = extent / f(side - 1)
    return GridGeometry(float(alpha), side, float(beta), k, float(extent), float(diagonal), float(step))


def _positions(g: GridGeometry, dtype) -> np.ndarray:
    """Grid positions beta, beta+step, … accumulated one addition at a time, as v1.0 does."""
    out = np.empty(g.side, dtype=dtype)
    v = dtype(g.beta)
    step = dtype(g.step)
    for i in range(g.side):
        out[i] = v
        v = dtype(v + step)
    return out


# --------------------------------------------------------------------------- the rasteriser
Blocks = Callable[[], Iterable[tuple[np.ndarray, Sequence[np.ndarray]]]]
MODES = ("two_sample", "one_sample", "overlap")


def _check(coords, channels, mode: str, dt) -> tuple[np.ndarray, list[np.ndarray]]:
    if mode not in MODES:
        raise ValueError("mode must be two_sample, one_sample or overlap")
    xy = np.asarray(coords, dtype=dt)
    if xy.ndim != 2 or xy.shape[1] != 2:
        raise ValueError("coords must have shape (n, 2)")
    want = 1 if mode == "overlap" else 2
    if len(channels) != want:
        raise ValueError(f"mode {mode} takes {want} channel(s), got {len(channels)}")
    chans = [np.asarray(c, dtype=dt).ravel() for c in channels]
    if any(len(c) != len(xy) for c in chans):
        raise ValueError("every channel needs one value per point")
    return xy, chans


def rasterise(coords, channels, settings: Settings = Settings(), *, mode: str,
              pairs_once: bool = False, compat_v1: bool = False) -> Landscape:
    """`mode` "two_sample" or "one_sample": channels = (exp, ctr) from land; "overlap":
    channels = (to,) from landtop. `pairs_once`: the overlap points hold each node pair once
    (landtop default mode, D-20); k is then halved, rounded up, so a map at a given smoothness
    averages as many distinct pairs as v1.0's doubled point set did (D-36)."""
    dt = np.float32 if compat_v1 else np.float64
    xy, chans = _check(coords, channels, mode, dt)
    if not compat_v1:
        return rasterise_blocks(lambda: [(xy, chans)], settings, mode=mode, pairs_once=pairs_once)
    if len(xy) < 1:   # v1.0 read past its arrays on an empty set
        raise LandscapeError("a landscape needs at least 2 points, got 0")
    g = geometry(settings, compat_v1=True)
    if mode == "overlap":
        values = [chans[0]]
    else:
        exp, ctr = chans
        total = exp + ctr
        with np.errstate(divide="ignore", invalid="ignore"):
            z = np.where(total == 0, dt(0), exp / total)                     # RULE-018
        values = [z, _normalise_signal(exp, True), _normalise_signal(ctr, True)]
    xy = _normalise_coords(xy, True)                                            # RULE-020
    pos = _positions(g, dt)
    floor = _floor_mask(xy, pos, g, dt)                                         # RULE-021
    pts, vals = _assemble_v1(xy, values, floor, pos)                            # RULE-022 (v1)
    grids = _knn_v1(pts, vals, pos, g)                                          # RULE-023 (v1)
    return _finish(grids, g, mode, True)                                        # RULE-024


def rasterise_blocks(blocks: Blocks, settings: Settings = Settings(), *, mode: str,
                     pairs_once: bool = False) -> Landscape:
    """Default mode over a stream of point blocks: `blocks()` returns an iterable of
    (coords (m, 2), channels) and is called twice (bounds, then the grid; three times if a tie
    must be resolved), so a caller can regenerate large point sets instead of holding them
    (landtop, D-22). Memory is bounded by one block plus the grid's candidate lists.

    Q2l/D-31: each cell gets the exact mean of its k nearest points, ties broken by input order
    (data points in stream order, then floor points in row-major order). D-32: every data point
    counts. D-34: errors instead of NaN or empty figures."""
    if mode not in MODES:
        raise ValueError("mode must be two_sample, one_sample or overlap")
    g = geometry(settings)
    if mode == "overlap" and pairs_once:
        g = replace(g, k=math.ceil(g.k / 2))
    nch = 1 if mode == "overlap" else 2

    # pass 1: number of points, bounding box, signal maxima
    n, lo, hi = 0, np.full(2, np.inf), np.full(2, -np.inf)
    top = np.full(nch, -np.inf)
    for xy, chans in blocks():
        xy, chans = _check(xy, chans, mode, np.float64)
        if not len(xy):
            continue
        if not (np.isfinite(xy).all() and all(np.isfinite(c).all() for c in chans)):
            raise LandscapeError("coordinates and signals must be finite numbers")
        n += len(xy)
        lo, hi = np.minimum(lo, xy.min(axis=0)), np.maximum(hi, xy.max(axis=0))
        top = np.maximum(top, [c.max() for c in chans])
    if n < 2:
        raise LandscapeError(f"a landscape needs at least 2 points, got {n}")
    if mode != "overlap" and not (top > 0).all():
        raise LandscapeError("no positive signal to normalise: every value is zero or negative")
    # RULE-020 (reviewed 2026-11-28: "scale by the range"): the larger of the x and y ranges is
    # scaled to 1 and the bounding box centred on (0.5, 0.5), so every network fills the plot the
    # same way. v1.0 divided by the largest coordinate *value* (kept in compat mode, and chosen by
    # settings.scale == "v1"): a network then keeps its size relative to its coordinates' origin.
    centre = lo / 2 + hi / 2                      # halves first: no overflow near the float limit
    span = hi / 2 - lo / 2
    if settings.scale == "v1":
        e = max(hi[0], hi[1])
        if not (np.isfinite(e) and e > 0):
            raise LandscapeError("--scale v1 divides by the largest coordinate, which must be positive")
        if not 2 * max(span[0], span[1]) > 0:
            raise LandscapeError("the network has no extent to scale: all points share one position")
    else:
        e = 2 * max(span[0], span[1])
        if not (np.isfinite(e) and e > 0):
            raise LandscapeError("the network has no extent to scale: all points share one position")
    shift = 0.5 - centre / e

    pos = _positions(g, np.float64)
    gx, gy = np.meshgrid(pos, pos, indexing="ij")
    cells = np.column_stack([gx.ravel(), gy.ravel()])        # row-major: cell i*side + j
    nv = 1 if mode == "overlap" else 3
    knn = _CandidateLists(cells, g.k + 8, nv)
    near = np.zeros(len(cells), dtype=bool)

    def points(prepared_only=False):
        offset = 0
        for xy, chans in blocks():
            xy, chans = _check(xy, chans, mode, np.float64)
            if not len(xy):
                continue
            p = xy / e + shift
            if mode == "overlap":
                vals = np.column_stack(chans)
            else:
                exp, ctr = chans
                total = exp + ctr
                with np.errstate(divide="ignore", invalid="ignore"):
                    z = np.where(total == 0, 0.0, exp / total)                # RULE-018
                vals = np.column_stack([z, exp / top[0] * 0.95 + 0.05,       # RULE-019
                                        ctr / top[1] * 0.95 + 0.05])
            yield p, vals, offset
            offset += len(p)

    # pass 2: floor mask (RULE-021: floor when no data point lies within alpha) and data k-NN
    for p, vals, offset in points():
        tree = cKDTree(p, balanced_tree=False)
        d, _ = tree.query(cells, k=1, distance_upper_bound=np.nextafter(g.alpha, np.inf))
        near |= d <= g.alpha
        knn.merge(tree, p, vals, offset)
    floor = ~near
    floor_xy = cells[floor]
    if len(floor_xy):
        knn.merge(cKDTree(floor_xy, balanced_tree=False), floor_xy, np.zeros((len(floor_xy), nv)), n)
    total = n + len(floor_xy)
    k = min(g.k, total)
    unsure = knn.unsure(k, total)
    if unsure.any():   # a tie at the k-th distance runs past the stored candidates: resolve exactly
        extra = [(p, vals, off) for p, vals, off in points()]   # one block at a time below
        knn.resolve(unsure, k, (blk for blk in extra), floor_xy, n, nv)
    grids = [knn.vals[:, :k, c].mean(axis=1).reshape(g.side, g.side) for c in range(nv)]
    return _finish(grids, g, mode, False)


class _CandidateLists:
    """Per grid cell, the K nearest points seen so far, ordered by (distance, global index).
    Distances are recomputed with one formula, sqrt(dx² + dy²), whichever tree found the point."""

    def __init__(self, cells: np.ndarray, size: int, nv: int) -> None:
        self.cells, self.size = cells, size
        c = len(cells)
        self.dist = np.full((c, size), np.inf)
        self.idx = np.full((c, size), np.iinfo(np.int64).max, dtype=np.int64)
        self.vals = np.zeros((c, size, nv))
        self.xy = np.zeros((c, size, 2))

    def _dist(self, xy: np.ndarray) -> np.ndarray:
        dx = self.cells[:, None, 0] - xy[..., 0]
        dy = self.cells[:, None, 1] - xy[..., 1]
        return np.sqrt(dx * dx + dy * dy)

    def merge(self, tree: cKDTree, p: np.ndarray, vals: np.ndarray, offset: int) -> None:
        kk = min(self.size, len(p))
        _, i = tree.query(self.cells, k=kk)
        i = i.reshape(len(self.cells), kk)
        xy, v = p[i], vals[i]
        d = self._dist(xy)
        D = np.concatenate([self.dist, d], axis=1)
        I = np.concatenate([self.idx, i.astype(np.int64) + offset], axis=1)
        order = np.lexsort((I, D), axis=1)[:, :self.size]
        take = lambda a: np.take_along_axis(a, order, 1)
        self.dist, self.idx = take(D), take(I)
        self.vals = np.take_along_axis(np.concatenate([self.vals, v], axis=1), order[..., None], 1)
        self.xy = np.take_along_axis(np.concatenate([self.xy, xy], axis=1), order[..., None], 1)

    def unsure(self, k: int, total: int) -> np.ndarray:
        if total <= self.size:
            return np.zeros(len(self.cells), dtype=bool)
        return self.dist[:, self.size - 1] <= self.dist[:, k - 1]

    def resolve(self, unsure, k, blocks, floor_xy, n, nv) -> None:
        """Every point at or inside the k-th distance of each unsure cell, by ball queries; memory
        is bounded by the size of the tie."""
        rows = np.flatnonzero(unsure)
        radius = self.dist[rows, k - 1]
        found = {r: [] for r in rows}
        sources = list(blocks) + ([(floor_xy, np.zeros((len(floor_xy), nv)), n)] if len(floor_xy) else [])
        for p, vals, offset in sources:
            tree = cKDTree(p, balanced_tree=False)
            hits = tree.query_ball_point(self.cells[rows], np.nextafter(radius, np.inf))
            for r, rad, h in zip(rows, radius, hits):
                if not h:
                    continue
                h = np.asarray(h)
                dx, dy = self.cells[r, 0] - p[h, 0], self.cells[r, 1] - p[h, 1]
                d = np.sqrt(dx * dx + dy * dy)
                keep = d <= rad
                found[r] += list(zip(d[keep], h[keep] + offset, vals[h[keep]]))
        for r, items in found.items():
            items.sort(key=lambda t: (t[0], t[1]))
            for m, (d, gi, v) in enumerate(items[:k]):
                self.dist[r, m], self.idx[r, m], self.vals[r, m] = d, gi, v


def _normalise_signal(s: np.ndarray, compat_v1: bool) -> np.ndarray:
    """RULE-019: s/max·0.95 + 0.05 (the caller's arrays are not changed, unlike v1.0)."""
    top = s.max() if len(s) else s.dtype.type(0)
    if not compat_v1 and not top > 0:
        raise LandscapeError("no positive signal to normalise: every value is zero or negative")
    with np.errstate(divide="ignore", invalid="ignore"):
        return (s / top) * s.dtype.type(0.95) + s.dtype.type(0.05)


def _normalise_coords(xy: np.ndarray, compat_v1: bool) -> np.ndarray:
    """RULE-020: scale by the largest coordinate value e and centre the bounding box on (0.5, 0.5)."""
    t = xy.dtype.type
    lo, hi = xy.min(axis=0), xy.max(axis=0)
    e = hi[0] if hi[0] >= hi[1] else hi[1]
    if not compat_v1 and not e > 0:
        raise LandscapeError("coordinates must include a positive value to scale by")
    centre = ((lo + hi) / t(2)) / e
    return (xy / e) + (t(0.5) - centre)


def _floor_mask(xy, pos, g: GridGeometry, dt) -> np.ndarray:
    """RULE-021: a grid position farther than alpha from every data point is floor (value 0).
    v1.0 starts the search at the grid diagonal, so a distance >= diagonal counts as the diagonal."""
    t = dt
    mask = np.empty((g.side, g.side), dtype=bool)
    for i in range(g.side):
        a = (t(pos[i]) - xy[:, 0]) ** 2                           # (n,)
        b = (pos[:, None] - xy[None, :, 1]) ** 2                  # (side, n)
        d = np.sqrt(a[None, :] + b)
        r = np.minimum(d.min(axis=1), t(g.diagonal))
        mask[i] = r > t(g.alpha)
    return mask


def _assemble_v1(xy, values, floor, pos):
    """RULE-022 as v1.0: a column sweep merging data points into the floor points. A data point is
    inserted before the floor point at (x_i, y_j) when x < x_i, or x == x_i and y < y_j; points at or
    past the last column never are (v1.0 defect, kept only here)."""
    side = len(pos)
    inserted = np.zeros(len(xy), dtype=bool)
    order_pts, order_vals = [], []
    nvals = len(values)
    for i in range(side):
        qx = pos[i]
        for j in range(side):
            py = pos[j]
            take = ~inserted & ((xy[:, 0] < qx) | ((xy[:, 0] == qx) & (xy[:, 1] < py)))
            if take.any():
                for m in np.flatnonzero(take):
                    order_pts.append((xy[m, 0], xy[m, 1]))
                    order_vals.append(tuple(v[m] for v in values))
                inserted |= take
            if floor[i, j]:
                order_pts.append((qx, py))
                order_vals.append((xy.dtype.type(0),) * nvals)
    dt = xy.dtype
    pts = np.array(order_pts, dtype=dt).reshape(-1, 2)
    vals = [np.array([v[c] for v in order_vals], dtype=dt) for c in range(nvals)]
    return pts, vals


def _knn_v1(pts, vals, pos, g: GridGeometry):
    """RULE-023 as v1.0, in 32-bit floats: per cell, the k nearest points in merged-list order,
    ties to the earlier point, point index k (0-based) never chosen (its distance is overwritten
    by the diagonal), and the mean summed in selection order."""
    t = np.float32
    k, side, n = g.k, g.side, len(pts)
    out = [np.empty((side, side), dtype=t) for _ in vals]
    block = max(1, 4_000_000 // max(n, 1))
    for i in range(side):
        a = (pos[i] - pts[:, 0]) ** 2
        for j0 in range(0, side, block):
            js = np.arange(j0, min(side, j0 + block))
            d = np.sqrt(a[None, :] + (pos[js, None] - pts[None, :, 1]) ** 2)   # (cells, n)
            if k < n:
                d[:, k] = np.inf                            # …which can then never win (strict <)
            sel = _k_smallest_stable(d, k)                  # (cells, k) in selection order
            for c, v in enumerate(vals):
                s = np.zeros(len(js), dtype=t)
                for m in range(k):
                    s = s + v[sel[:, m]]
                out[c][i, js] = s / t(k)
    return out


def _k_smallest_stable(d: np.ndarray, k: int) -> np.ndarray:
    """Indices of the k smallest entries per row, ordered by (distance, index)."""
    k = min(k, d.shape[1])
    kth = np.partition(d, k - 1, axis=1)[:, k - 1:k]
    lt = d < kth
    eq = d == kth
    need = k - lt.sum(axis=1, keepdims=True)
    take = lt | (eq & (np.cumsum(eq, axis=1) <= need))
    rows, cols = np.nonzero(take)                        # cols ascending within each row
    cols = cols.reshape(d.shape[0], k)
    dist = np.take_along_axis(d, cols, axis=1)
    return np.take_along_axis(cols, np.argsort(dist, axis=1, kind="stable"), axis=1)


def _finish(grids, g: GridGeometry, mode: str, compat_v1: bool) -> Landscape:
    """RULE-024: exp/ctr grids divided by their maximum (z and TO are not rescaled), y flipped."""
    flip = lambda m: m[:, ::-1].copy()
    if mode == "overlap":
        if not compat_v1 and not grids[0].max() > 0:
            raise LandscapeError("no grid cell is close enough to the network at this contrast and "
                                 "smoothness (or the coordinates put it off the grid); lower "
                                 "--contrast or raise --smoothness")
        to = flip(grids[0])
        return Landscape(to, to, g, two_sample=False, overlap=True)
    z, e, c = grids
    if compat_v1:   # v1.0's maximum search skips column 1 of rows 2+ (lines 329-335)
        top = lambda m: max(m[0, 0], m[:, 1:].max()) if m.shape[1] > 1 else m[0, 0]
    else:
        top = lambda m: m.max()
    if not compat_v1 and not (top(e) > 0 and top(c) > 0):
        # every cell took floor points only (v1.0 then divided 0 by 0 and drew a NaN figure)
        raise LandscapeError("no grid cell is close enough to the data at this contrast and "
                             "smoothness; lower --contrast or raise --smoothness")
    with np.errstate(divide="ignore", invalid="ignore"):
        e, c = e / top(e), c / top(c)
    two = mode == "two_sample"
    return Landscape(flip(z) if two else flip(e), flip(c), g, two_sample=two, overlap=False)
