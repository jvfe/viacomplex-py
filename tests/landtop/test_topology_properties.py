"""Seeded random graphs: viacomplex.topology against brute-force O(n^2) references.

`helpers.ref_overlap` is a literal transcription of landtop.f90:297-391 (neighbour lists, shared
neighbour count, teta, kt, row-major ordered pairs, TO > 0 kept). RULE-025/028/029.
"""

from __future__ import annotations

from collections import deque

import numpy as np
import pytest

from .helpers import direct_network, random_links, ref_degrees, ref_overlap
from viacomplex.topology import adjacency, degrees, overlap_pairs, overlap_points

# (seed, n, p): sizes from 2 to 70, sparse to dense, with isolated nodes likely in the sparse ones
CASES = [(1, 2, 1.0), (2, 3, 0.5), (3, 8, 0.3), (4, 12, 0.15), (5, 20, 0.1), (6, 25, 0.5),
         (7, 30, 0.05), (8, 40, 0.08), (9, 50, 0.2), (10, 70, 0.04), (11, 15, 0.9), (12, 35, 0.02)]


def graph(seed, n, p):
    rng = np.random.default_rng(seed)
    links = random_links(rng, n, p)
    coords = np.round(rng.random((n, 2)), 4)
    return direct_network(n, links, coords), links, coords


def distances_le_2(n, links):
    nb = [set() for _ in range(n)]
    for a, b in links:
        nb[a].add(b)
        nb[b].add(a)
    out = set()
    for s in range(n):
        dist = {s: 0}
        q = deque([s])
        while q:
            u = q.popleft()
            if dist[u] == 2:
                continue
            for v in nb[u]:
                if v not in dist:
                    dist[v] = dist[u] + 1
                    q.append(v)
        out |= {(s, t) for t, d in dist.items() if 0 < d <= 2}
    return out


@pytest.mark.parametrize("seed,n,p", CASES)
def test_rule025_degrees_equal_brute_force(seed, n, p):
    net, links, _ = graph(seed, n, p)
    assert degrees(net).tolist() == ref_degrees(n, links)


@pytest.mark.parametrize("seed,n,p", CASES)
def test_rule025_adjacency_equals_dense_reference(seed, n, p):
    net, links, _ = graph(seed, n, p)
    want = np.zeros((n, n), dtype=int)
    for a, b in links:
        want[a, b] = want[b, a] = 1
    assert np.array_equal(adjacency(net).toarray(), want)


@pytest.mark.parametrize("seed,n,p", CASES)
def test_rule028_rule029_overlap_pairs_equal_brute_force_in_order(seed, n, p):
    net, links, _ = graph(seed, n, p)
    pairs, to = overlap_pairs(net)
    want_pairs, want_to = ref_overlap(n, links)
    assert pairs.tolist() == [list(x) for x in want_pairs]
    assert to.tolist() == pytest.approx(want_to, rel=1e-12, abs=0)


@pytest.mark.parametrize("seed,n,p", CASES)
def test_rule028_emitted_pairs_are_exactly_those_within_distance_2(seed, n, p):
    net, links, _ = graph(seed, n, p)
    pairs, _ = overlap_pairs(net)
    assert {tuple(x) for x in pairs.tolist()} == distances_le_2(n, links)


@pytest.mark.parametrize("seed,n,p", CASES)
def test_rule028_symmetry_bounds_even_count_no_diagonal(seed, n, p):
    net, _, _ = graph(seed, n, p)
    pairs, to = overlap_pairs(net)
    d = {(int(i), int(j)): float(v) for (i, j), v in zip(pairs, to)}
    assert len(d) == len(to) and len(to) % 2 == 0
    for (i, j), v in d.items():
        assert i != j
        assert d[(j, i)] == v
        assert 0 < v <= 1


@pytest.mark.parametrize("seed,n,p", CASES)
def test_rule028_link_order_and_orientation_do_not_change_the_result(seed, n, p):
    net, links, coords = graph(seed, n, p)
    rng = np.random.default_rng(seed + 1000)
    shuffled = [links[k][::-1] if rng.random() < 0.5 else links[k] for k in rng.permutation(len(links))]
    p1, t1 = overlap_pairs(net)
    p2, t2 = overlap_pairs(direct_network(n, shuffled, coords))
    assert np.array_equal(p1, p2)
    assert np.array_equal(t1, t2)


@pytest.mark.parametrize("seed,n,p", CASES)
def test_rule029_points_are_midpoints_of_overlap_pairs(seed, n, p):
    net, _, coords = graph(seed, n, p)
    op = overlap_points(net, compat_v1=True)
    pairs, to = overlap_pairs(net)
    assert np.array_equal(op.pairs, pairs) and np.array_equal(op.value, to)
    want = (coords[pairs[:, 0]] + coords[pairs[:, 1]]) / 2 if len(pairs) else np.zeros((0, 2))
    assert op.coords.shape == (len(pairs), 2)
    assert np.allclose(op.coords, want, rtol=1e-15, atol=0)


@pytest.mark.parametrize("seed", range(20, 26))
def test_rule028_linked_pair_value_is_l_plus_1_over_min_degree(seed):
    # a linked pair: (l + 1) / (min k + 1 - 1); independent restatement of the formula
    net, links, _ = graph(seed, 18, 0.25)
    k = degrees(net)
    a = adjacency(net).toarray()
    shared = a @ a
    d = {(int(i), int(j)): float(v) for (i, j), v in zip(*overlap_pairs(net))}
    for x, y in links:
        assert d[(x, y)] == pytest.approx((shared[x, y] + 1) / min(k[x], k[y]), rel=1e-12)
