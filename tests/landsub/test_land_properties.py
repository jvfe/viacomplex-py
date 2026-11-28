"""Property checks of landscape_points over fixed, seeded random networks and expressions.

  RULE-011 every link point is the midpoint of its endpoints; exp/ctr are the endpoint means
  RULE-012 node points come in network order; edgenode = node + edge
  RULE-010 links never contain a self-loop or an unordered pair twice
  Q2i      default = compat minus unmatched nodes and the links touching them
  RULE-054 one-sample ctr is 1 everywhere
"""

from __future__ import annotations

import numpy as np
import pytest

from .helpers import expr_text, medusa_text, rows_of, write
from viacomplex.io import read_expression
from viacomplex.land import landscape_points
from viacomplex.network import read_network

SEEDS = list(range(12))


def random_case(tmp_path, seed: int, samples: int = 2):
    rng = np.random.default_rng(1000 + seed)
    n = int(rng.integers(3, 30))
    names = [f"g{seed}_{i}" for i in rng.permutation(n * 3)[:n]]
    coords = np.round(rng.random((n, 2)), 4)
    m = int(rng.integers(1, 3 * n))
    edges = [(names[a], names[b]) for a, b in rng.integers(0, n, size=(m, 2))]
    matched = [nm for nm in names if rng.random() < 0.7]
    rows = []
    for nm in matched:
        for _ in range(int(rng.integers(1, 4))):
            rows.append((f"p{len(rows)}", nm, *np.round(rng.uniform(0, 3000, 2), 3)))
    rows.append(("pz", "UNRELATED", 1.0, 2.0))
    d = tmp_path / f"s{seed}"
    d.mkdir()
    net = read_network(write(d / "net.dat", medusa_text(edges, [(nm, x, y) for nm, (x, y) in zip(names, coords)])))
    expr = read_expression(write(d / "expr.dat", expr_text(rows)), samples=samples)
    return net, expr, set(matched), rows


def node_signal(rows, gene, col):
    vals = [r[2 + col] for r in rows if r[1] == gene]
    return sum(vals) / len(vals)


@pytest.mark.parametrize("seed", SEEDS)
def test_rule011_link_points_are_midpoints_and_means_compat(tmp_path, seed):
    net, expr, _, _ = random_case(tmp_path, seed)
    nodes = landscape_points(net, net.nodes, expr, build="node", compat_v1=True)
    links = landscape_points(net, net.nodes, expr, build="edge", compat_v1=True)
    nr, lr = rows_of(nodes), rows_of(links)
    assert len(nr) == len(net.nodes) and len(lr) == len(net.links)
    for (a, b), r in zip(net.links, lr):
        want = tuple((nr[a][k] + nr[b][k]) / 2 for k in range(4))
        assert r == pytest.approx(want, rel=1e-12, abs=1e-12)


@pytest.mark.parametrize("seed", SEEDS)
def test_rule009_node_signal_is_probe_mean_in_network_order(tmp_path, seed):
    net, expr, matched, rows = random_case(tmp_path, seed)
    lp = landscape_points(net, net.nodes, expr, build="node")
    expect = [(*net.coords[i], node_signal(rows, nm, 0), node_signal(rows, nm, 1))
              for i, nm in enumerate(net.nodes) if nm in matched]
    assert rows_of(lp) == [pytest.approx(e, rel=1e-12) for e in expect]
    assert lp.not_found == tuple(nm for nm in net.nodes if nm not in matched)


@pytest.mark.parametrize("seed", SEEDS)
def test_rule012_edgenode_is_node_plus_edge(tmp_path, seed):
    net, expr, _, _ = random_case(tmp_path, seed)
    for compat in (False, True):
        kw = dict(compat_v1=compat)
        n = landscape_points(net, net.nodes, expr, build="node", **kw)
        e = landscape_points(net, net.nodes, expr, build="edge", **kw)
        en = landscape_points(net, net.nodes, expr, build="edgenode", **kw)
        assert rows_of(en) == rows_of(n) + rows_of(e)
        assert en.kind == n.kind + e.kind
        assert set(n.kind) <= {"node"} and set(e.kind) <= {"link"}
        assert n.not_found == e.not_found == en.not_found


@pytest.mark.parametrize("seed", SEEDS)
def test_q2i_default_is_compat_minus_unmatched_nodes_and_their_links(tmp_path, seed):
    net, expr, matched, _ = random_case(tmp_path, seed)
    d = landscape_points(net, net.nodes, expr, build="edgenode")
    c = landscape_points(net, net.nodes, expr, build="edgenode", compat_v1=True)
    cr = rows_of(c)
    n = len(net.nodes)
    keep = [cr[i] for i, nm in enumerate(net.nodes) if nm in matched]
    keep += [cr[n + k] for k, (a, b) in enumerate(net.links)
             if net.nodes[a] in matched and net.nodes[b] in matched]
    assert rows_of(d) == keep
    assert d.not_found == c.not_found


@pytest.mark.parametrize("seed", SEEDS)
def test_rule010_links_have_no_self_loops_or_repeated_pairs(tmp_path, seed):
    net, _, _, _ = random_case(tmp_path, seed)
    assert all(a != b for a, b in net.links)
    pairs = [frozenset(l) for l in net.links]
    assert len(pairs) == len(set(pairs))
    assert all(0 <= i < len(net.nodes) for l in net.links for i in l)


@pytest.mark.parametrize("seed", SEEDS[:6])
def test_rule054_one_sample_ctr_is_exactly_1_everywhere(tmp_path, seed):
    net, expr, _, _ = random_case(tmp_path, seed, samples=1)
    for compat in (False, True):
        lp = landscape_points(net, net.nodes, expr, samples=1, compat_v1=compat)
        assert all(v == 1.0 for v in np.asarray(lp.ctr))


@pytest.mark.parametrize("seed", SEEDS[:6])
def test_rule009_compat_unmatched_nodes_have_exactly_zero_signal(tmp_path, seed):
    net, expr, matched, _ = random_case(tmp_path, seed)
    lp = landscape_points(net, net.nodes, expr, build="node", compat_v1=True)
    for nm, r in zip(net.nodes, rows_of(lp)):
        if nm not in matched:
            assert r[2:] == (0.0, 0.0)
