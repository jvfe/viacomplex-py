"""Helpers for the rasteriser suite: oracle-file parsers and small, literal reference
transcriptions of landdata.f90 used only to derive expectations and to check test preconditions.

Nothing here imports `viacomplex.grid` (the code under test). The references are deliberately
slow loops over small grids.
"""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np

F32 = np.float32
ENC = "latin-1"


# --------------------------------------------------------------------------- oracle files
def parse_points_dat(text: str) -> np.ndarray:
    """points.dat (ES16.8E2, 9 significant digits: every v1.0 REAL is recovered exactly)."""
    rows = [[F32(v) for v in line.split()] for line in text.splitlines()[1:] if line.strip()]
    return np.array(rows, dtype=F32)


def parse_grid_dat(text: str) -> tuple[str, np.ndarray, np.ndarray]:
    """grid.dat -> (header, matplot, controlplot) as float32 [i, j] (rows = first index i)."""
    lines = text.splitlines()
    cut = lines.index("# controlplot")
    mat = np.array([[F32(v) for v in l.split()] for l in lines[1:cut]], dtype=F32)
    ctl = np.array([[F32(v) for v in l.split()] for l in lines[cut + 1:]], dtype=F32)
    return lines[0], mat, ctl


def header_nn(header: str) -> int:
    assert header.startswith("# landplot nn="), header
    return int(header.split("nn=")[1].split()[0])


def header_field(header: str, key: str) -> str:
    return header.split(f"{key}=")[1].split()[0]


def write(path: Path, text: str) -> Path:
    Path(path).write_bytes(text.encode(ENC))
    return Path(path)


def medusa_text(edges, nodes) -> str:
    s = "*edges\n" + "".join(f"{a}\t{b}\n" for a, b in edges) + "*nodes\n"
    return s + "".join(f"{n}\t{x}\t{y}\n" for n, x, y in nodes)


def expr_text(rows, samples: int) -> str:
    head = "ID Gene SampleA" + (" SampleB" if samples == 2 else "")
    return head + "\n" + "".join("\t".join(str(v) for v in r) + "\n" for r in rows)


# --------------------------------------------------------------------------- references
def ref_positions(beta: float, step: float, side: int, dtype=np.float64) -> np.ndarray:
    """landdata.f90:172-200: p=beta, then p=p+increase per column (one rounding per addition)."""
    out, v = np.empty(side, dtype=dtype), dtype(beta)
    for i in range(side):
        out[i] = v
        v = dtype(v + dtype(step))
    return out


def ref_normalise_coords(xy, dtype=np.float64) -> np.ndarray:
    """landdata.f90:139-159 (RULE-020) transcribed: e = largest x or y value (b if b >= d else d),
    centre = (min+max)/2 / e, x' = x/e + (0.5 - centre)."""
    xy = np.asarray(xy, dtype=dtype).reshape(-1, 2)
    t = dtype
    a = b = xy[0, 0]
    c = d = xy[0, 1]
    for i in range(1, len(xy)):
        a = min(a, xy[i, 0]); b = max(b, xy[i, 0])
        c = min(c, xy[i, 1]); d = max(d, xy[i, 1])
    cx, cy = t((a + b) / t(2)), t((c + d) / t(2))
    e = b if b >= d else d
    cx, cy = t(cx / e), t(cy / e)
    out = np.empty_like(xy)
    out[:, 0] = xy[:, 0] / e + (t(0.5) - cx)
    out[:, 1] = xy[:, 1] / e + (t(0.5) - cy)
    return out


def ref_normalise_coords_range(xy) -> np.ndarray:
    """Default mode, RULE-020 as reviewed on 2026-11-28 ("scale by the range"): the larger of the
    x and y ranges becomes 1 and the bounding box is centred on (0.5, 0.5)."""
    xy = np.asarray(xy, dtype=float)
    lo, hi = xy.min(axis=0), xy.max(axis=0)
    e = max(hi[0] - lo[0], hi[1] - lo[1])
    return (xy - (lo + hi) / 2) / e + 0.5


def ref_floor_mask(xy, pos, alpha, gama) -> np.ndarray:
    """landdata.f90:177-201 (RULE-021): floor iff min(gama, nearest distance) > alpha."""
    t = xy.dtype.type
    side = len(pos)
    floor = np.zeros((side, side), dtype=bool)
    for i in range(side):
        for j in range(side):
            r1 = t(gama)
            for m in range(len(xy)):
                c = t(np.sqrt(t((pos[i] - xy[m, 0]) ** 2) + t((pos[j] - xy[m, 1]) ** 2)))
                if r1 > c:
                    r1 = c
            floor[i, j] = r1 > t(alpha)
    return floor


def ref_assemble_v1(xy, floor, pos, strict: bool = True) -> list[tuple[str, int]]:
    """landdata.f90:207-254 (RULE-022) transcribed. Returns the merged list as ('data', m) or
    ('floor', i*side+j) items. In the source q is the column x (outer loop) and p the row y.
    strict=False swaps line 229's `coord(m,2).lt.p` for `.le.` (only to check test preconditions)."""
    side = len(pos)
    band = [0] * len(xy)
    out: list[tuple[str, int]] = []
    for i in range(side):
        q = pos[i]
        for j in range(side):
            p = pos[j]
            for m in range(len(xy)):
                if xy[m, 0] < q and band[m] == 0:
                    out.append(("data", m)); band[m] = 10
                elif xy[m, 0] == q and (xy[m, 1] < p if strict else xy[m, 1] <= p) and band[m] == 0:
                    out.append(("data", m)); band[m] = 10
            if not floor[i, j]:
                continue
            out.append(("floor", i * side + j))
    return out


def ref_geometry64(contrast=50.0, resolution=25.0, zoom=50.0, smoothness=50.0):
    """RULE-013..017 in float64 (clamps as landdata.f90:69-107)."""
    c = 99.0 if contrast >= 100 else (0.0 if contrast <= 0 else contrast)
    alpha = 0.1 - 0.1 * (c / 100)
    side = int(min(max(resolution, 0), 100) / 100 * 210 + 30)
    beta = 0.2 * (min(max(zoom, 0), 100) / 100) - 0.2
    s = 1.0 if smoothness <= 0 else (100.0 if smoothness > 100 else smoothness)
    k = max(int(s / 100 * 18), 1)
    extent = 1 + abs(beta) - beta
    return dict(alpha=alpha, side=side, beta=beta, k=k, extent=extent,
                diagonal=math.sqrt(2 * extent * extent), step=extent / (side - 1))


def ref_default(coords, channels, mode: str, k: int | None = None, **settings):
    """Brute-force default mode (D-31..D-33), float64, unflipped [i, j] grids.

    Points = every data point (input order) then the floor points (row-major i, j); each cell
    takes the mean of its k nearest by (distance, list index). exp/ctr grids are divided by their
    true maximum. Returns (grids, ambiguous) where `ambiguous` marks cells whose k-th distance is
    within 1e-12 of the next one AND the tied candidates carry different values (the result there
    depends on rounding of the distances, not on the rule)."""
    g = ref_geometry64(**settings)
    if k is not None:
        g["k"] = k
    xy = ref_normalise_coords_range(coords)
    if mode == "overlap":
        vals = [np.asarray(channels[0], dtype=float)]
    else:
        exp, ctr = (np.asarray(c, dtype=float) for c in channels)
        tot = exp + ctr
        z = np.where(tot == 0, 0.0, exp / np.where(tot == 0, 1, tot))
        vals = [z, exp / exp.max() * 0.95 + 0.05, ctr / ctr.max() * 0.95 + 0.05]
    pos = ref_positions(g["beta"], g["step"], g["side"])
    side = g["side"]
    # floor mask, vectorised but literal: nearest distance (capped at the diagonal) > alpha
    gx, gy = np.meshgrid(pos, pos, indexing="ij")
    d_all = np.sqrt((gx[..., None] - xy[:, 0]) ** 2 + (gy[..., None] - xy[:, 1]) ** 2)
    floor = np.minimum(d_all.min(axis=2), g["diagonal"]) > g["alpha"]
    fi, fj = np.nonzero(floor)
    pts = np.concatenate([xy, np.column_stack([pos[fi], pos[fj]])])
    pv = [np.concatenate([v, np.zeros(len(fi))]) for v in vals]
    kk = min(g["k"], len(pts))
    grids = [np.zeros((side, side)) for _ in vals]
    ambiguous = np.zeros((side, side), dtype=bool)
    nfloor = np.zeros((side, side), dtype=int)
    for i in range(side):
        for j in range(side):
            d = np.sqrt((pos[i] - pts[:, 0]) ** 2 + (pos[j] - pts[:, 1]) ** 2)
            order = np.lexsort((np.arange(len(d)), d))
            sel = order[:kk]
            nfloor[i, j] = int((sel >= len(xy)).sum())
            if kk < len(d):
                dk = d[order[kk - 1]]
                near = np.flatnonzero(np.abs(d - dk) <= 1e-12)
                if len(near) > 1 and any(len({float(v[n]) for n in near}) > 1 for v in pv):
                    inside = np.isin(near, sel)
                    ambiguous[i, j] = not (inside.all() or (~inside).all())
            for c, v in enumerate(pv):
                grids[c][i, j] = v[sel].mean()
    if mode != "overlap":
        with np.errstate(divide="ignore", invalid="ignore"):   # an all-floor grid is 0/0
            grids[1] = grids[1] / grids[1].max()
            grids[2] = grids[2] / grids[2].max()
    return grids, ambiguous, nfloor, g, pos, xy, floor


def flip(m: np.ndarray) -> np.ndarray:
    """RULE-024: column j of the plotted grid is column side-1-j of the computed one."""
    return m[:, ::-1]
