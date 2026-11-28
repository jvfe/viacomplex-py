"""Topological overlap of a network and its landscape points (the `landtop` command's data stage).

Rules: RULE-025 (degree), RULE-028 (Ravasz topological overlap), RULE-029 (a point per node pair
with TO > 0, at the pair's midpoint; brief Q5 fixes v1.0's duplicate copy of every pair). RULE-026/027 (links among neighbours, clustering) fed
nothing in v1.0 and are not migrated.

v1.0 built a dense n×n matrix (SEC-006). Here A·A is formed one block of rows at a time and only
the pairs that overlap are kept, so working memory is bounded by the block. The *output* still grows
with the number of overlapping pairs, which for dense, low-diameter gene networks approaches n²/4
(a 20k-node, 549k-link network with hubs gives about 1.1e8 pairs). `iter_overlap_blocks` lets a
caller stream them instead of holding them all.
"""

from __future__ import annotations

from collections.abc import Iterator
from dataclasses import dataclass

import numpy as np
from scipy import sparse

from viacomplex.network import Network


@dataclass(frozen=True, eq=False)   # ndarray fields: identity equality, hashable
class OverlapPoints:
    coords: np.ndarray     # (k, 2) pair midpoints
    value: np.ndarray      # (k,) TO of the pair
    pairs: np.ndarray      # (k, 2) 0-based node indices (i, j), i != j
    ordered_pairs: bool = False   # True: v1.0's layout, every pair twice (i, j) and (j, i) (D-20a)
    # May be empty (e.g. a network with no links): consumers must check len().

    def __post_init__(self) -> None:
        k = len(self.value)
        if self.coords.shape != (k, 2) or self.pairs.shape != (k, 2):
            raise ValueError("coords and pairs must have shape (len(value), 2)")
        for name in ("coords", "value", "pairs"):
            a = np.array(getattr(self, name), copy=True)   # never freeze the caller's arrays
            a.flags.writeable = False
            object.__setattr__(self, name, a)

    def __len__(self) -> int:
        return len(self.value)


def adjacency(network: Network) -> sparse.csr_array:
    """Symmetric 0/1 adjacency of the de-duplicated links. Self-loops are dropped here too, so a
    Network built directly (not by read_network) cannot inflate degrees (RULE-010)."""
    n = len(network.nodes)
    links = np.array(network.links, dtype=np.intp).reshape(-1, 2)
    links = links[links[:, 0] != links[:, 1]]
    rows = np.concatenate([links[:, 0], links[:, 1]])
    cols = np.concatenate([links[:, 1], links[:, 0]])
    a = sparse.csr_array((np.ones(len(rows), dtype=np.int64), (rows, cols)), shape=(n, n))
    a.sum_duplicates()
    a.data[:] = 1
    return a


def degrees(network: Network) -> np.ndarray:
    """RULE-025: number of de-duplicated links touching each node."""
    return np.asarray(adjacency(network).sum(axis=1)).ravel().astype(np.int64)


def iter_overlap_blocks(network: Network, *, upper_only: bool = False,
                        block_rows: int = 512) -> Iterator[tuple[np.ndarray, np.ndarray]]:
    """RULE-028, one block of rows at a time: yields (pairs, to) in row-major order for the pairs
    i != j (or i < j with upper_only) with TO = (l_ij + a_ij) / (min(k_i, k_j) + 1 - a_ij) > 0.
    The link flag rides in the same sparse sum as the shared-neighbour count (s = l + a·(n+1)), so
    no merge or sort of the two contributions is needed."""
    a = adjacency(network)
    n = a.shape[0]
    k = np.asarray(a.sum(axis=1)).ravel().astype(np.float64)
    big = n + 1                                   # l_ij <= n - 2 < big
    for r0 in range(0, n, block_rows):
        r1 = min(n, r0 + block_rows)
        sub = a[r0:r1]
        s = sparse.csr_array(sub @ a + sub * big)
        s.sum_duplicates()
        s.sort_indices()
        rows = np.repeat(np.arange(r0, r1), np.diff(s.indptr))
        cols = s.indices
        keep = cols > rows if upper_only else cols != rows
        rows, cols, d = rows[keep], cols[keep].astype(np.intp), s.data[keep]
        a_ij, l_ij = d // big, d % big
        to = (l_ij + a_ij) / (np.minimum(k[rows], k[cols]) + 1 - a_ij)
        nz = to > 0
        yield np.column_stack([rows[nz], cols[nz]]).astype(np.intp), to[nz]


def max_overlap_pairs(network: Network) -> int:
    """An upper bound on the unordered pairs with TO > 0 (V2-005): a pair has TO > 0 only if it is
    linked or shares a neighbour, so there are at most |links| + sum over nodes of C(k, 2)."""
    k = np.bincount(np.asarray(network.links, dtype=np.intp).ravel(), minlength=len(network.nodes)) \
        if network.links else np.zeros(0, dtype=np.intp)
    return int(len(network.links) + (k.astype(np.int64) * (k - 1) // 2).sum())


def overlap_pairs(network: Network) -> tuple[np.ndarray, np.ndarray]:
    """RULE-028: every ordered pair i != j with TO > 0, in row-major order (i, then j), and its
    TO = (l_ij + a_ij) / (min(k_i, k_j) + 1 - a_ij), l_ij = shared neighbours, a_ij = linked."""
    return _collect(iter_overlap_blocks(network))


def _collect(blocks) -> tuple[np.ndarray, np.ndarray]:
    parts = list(blocks)
    if not parts:
        return np.empty((0, 2), dtype=np.intp), np.empty(0)
    return np.concatenate([p for p, _ in parts]).reshape(-1, 2), np.concatenate([t for _, t in parts])


def iter_overlap_points(network: Network, *, compat_v1: bool = False,
                        block_rows: int = 512) -> Iterator[OverlapPoints]:
    """RULE-029 in blocks (see overlap_points), for streaming large networks to disk."""
    c = network.coords
    for pairs, to in iter_overlap_blocks(network, upper_only=not compat_v1, block_rows=block_rows):
        yield OverlapPoints((c[pairs[:, 0]] + c[pairs[:, 1]]) / 2, to, pairs, ordered_pairs=compat_v1)


def overlap_points(network: Network, *, compat_v1: bool = False) -> OverlapPoints:
    """RULE-029: a point at the midpoint of every node pair with TO > 0, carrying the TO.
    Brief Q5: each pair appears once (i < j, row-major). v1: one point per ordered pair, so every
    pair twice, at the same place with the same value."""
    pairs, to = _collect(iter_overlap_blocks(network, upper_only=not compat_v1))
    c = network.coords
    mid = (c[pairs[:, 0]] + c[pairs[:, 1]]) / 2 if len(pairs) else np.empty((0, 2))
    return OverlapPoints(mid, to, pairs, ordered_pairs=compat_v1)
