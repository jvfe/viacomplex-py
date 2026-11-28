"""landtop reads networks through the shared reader (viacomplex.network, migrated with landsub).

Parsing itself is covered in depth by landsub's test_network_*.py. Here: landtop gets the same
parsing for both formats and every tag capitalisation, and the shipped networks give one graph.
  RULE-058 v1.0 landtop accepts only *edges/*Edges and *vertices/*Vertices; the new reader accepts
           every capitalisation (D-05, intended difference; v1.0 facts pinned in test_oracle_live.py)
  RULE-059/060 Medusa and Pajek structure; RULE-061 undeclared endpoint; RULE-010 de-dup
"""

from __future__ import annotations

import numpy as np
import pytest

from .conftest import shipped
from .helpers import medusa_text, pajek_text, rows_of, write
from viacomplex.land import load_builtin_model
from viacomplex.network import NetworkFormatError, read_network
from viacomplex.topology import degrees, overlap_pairs, overlap_points

NODES = [("A", 0.2, 0.2), ("B", 0.6, 0.2), ("C", 0.4, 0.6), ("D", 0.1, 0.5)]
EDGES = [("A", "B"), ("B", "C"), ("C", "A"), ("A", "D")]
PAJEK_EDGES = [(1, 2), (2, 3), (3, 1), (1, 4)]
TRIANGLE_PENDANT_ROWS = [(0.4, 0.2, 1), (0.3, 0.4, 1), (0.15, 0.35, 1), (0.4, 0.2, 1), (0.5, 0.4, 1),
                         (0.35, 0.35, 0.5), (0.3, 0.4, 1), (0.5, 0.4, 1), (0.25, 0.55, 0.5),
                         (0.15, 0.35, 1), (0.35, 0.35, 0.5), (0.25, 0.55, 0.5)]


def by_name(net, names) -> dict[tuple[str, str], float]:
    pairs, to = overlap_pairs(net)
    return {(names[i], names[j]): float(v) for (i, j), v in zip(pairs.tolist(), to.tolist())}


@pytest.mark.parametrize("tag", ["*edges", "*Edges", "*EDGES", "*eDGES"])
def test_rule058_medusa_any_tag_capitalisation_gives_the_same_points(tmp_path, tag):
    net = read_network(write(tmp_path / "n.dat", medusa_text(EDGES, NODES, head=tag)))
    assert rows_of(overlap_points(net, compat_v1=True)) == [pytest.approx(r, rel=1e-12) for r in TRIANGLE_PENDANT_ROWS]


@pytest.mark.parametrize("tag", ["*vertices", "*Vertices", "*VERTICES"])
@pytest.mark.parametrize("sep", ["*Edges", "*edges", "*Arcs"])
def test_rule058_rule060_pajek_any_tag_capitalisation_gives_the_same_points(tmp_path, tag, sep):
    net = read_network(write(tmp_path / "n.net", pajek_text(NODES, PAJEK_EDGES, head=tag, sep_tag=sep)))
    assert net.format == "pajek"
    assert rows_of(overlap_points(net, compat_v1=True)) == [pytest.approx(r, rel=1e-12) for r in TRIANGLE_PENDANT_ROWS]


def test_rule060_pajek_weights_ignored(tmp_path):
    net = read_network(write(tmp_path / "n.net", pajek_text(NODES, PAJEK_EDGES, weights=True)))
    assert rows_of(overlap_points(net, compat_v1=True)) == [pytest.approx(r, rel=1e-12) for r in TRIANGLE_PENDANT_ROWS]


def test_rule059_medusa_capital_nodes_separator_accepted(tmp_path):
    net = read_network(write(tmp_path / "n.dat", medusa_text(EDGES, NODES, sep_tag="*Nodes")))
    assert len(overlap_points(net, compat_v1=True)) == 12


def test_rule010_rule060_pajek_reversed_duplicate_counts_once(tmp_path):
    net = read_network(write(tmp_path / "n.net", pajek_text(NODES, PAJEK_EDGES + [(2, 1), (4, 4)])))
    assert degrees(net).tolist() == [3, 2, 2, 1]


def test_rule061_undeclared_endpoint_is_an_error_with_the_file_line(tmp_path):
    with pytest.raises(NetworkFormatError) as ei:
        read_network(write(tmp_path / "n.dat", medusa_text([("A", "B"), ("A", "FOO")], NODES)))
    assert ei.value.line == 3


def test_rule059_bad_coordinate_is_an_error_with_the_file_line(tmp_path):
    with pytest.raises(NetworkFormatError) as ei:
        read_network(write(tmp_path / "n.dat", "*edges\nA B\n*nodes\nA x 0.2\nB 0.3 0.4\n"))
    assert ei.value.line == 4


class TestShippedNetworks:
    def test_rule025_builtin_model_degrees(self):
        net, ids = load_builtin_model("symbol")
        d = degrees(net)
        assert len(d) == 180
        assert int(d.sum()) == 2 * 1175 == 2350       # netmod.ini: 1175 links, no duplicates
        assert int(d.max()) == 48 and int(d.min()) == 1
        assert d[:5].tolist() == [3, 21, 17, 17, 10]
        assert ids[0] == "AIFM1"

    def test_rule058_rule060_shipped_files_and_builtin_model_are_one_graph(self):
        # stab_network.dat (Medusa), stab_network.net (Pajek) and netmod.ini (by symbol) list the
        # nodes in different orders with different coordinates, but TO by gene symbol is identical.
        g, ids = load_builtin_model("symbol")
        m = read_network(shipped("stab_network.dat"))
        p = read_network(shipped("stab_network.net"))
        assert p.format == "pajek" and m.format == "medusa"
        a, b, c = by_name(g, ids), by_name(m, m.nodes), by_name(p, p.nodes)
        assert len(a) == len(b) == len(c) == 9150
        assert a.keys() == b.keys() == c.keys()
        for k in a:
            assert a[k] == pytest.approx(b[k], rel=1e-12) and b[k] == pytest.approx(c[k], rel=1e-12)

    def test_rule029_builtin_model_first_points(self):
        # analysis/viacomplex/oracle/baseline/land/landtop_gm/points.dat rows 1-2
        op = overlap_points(load_builtin_model("symbol")[0], compat_v1=True)
        assert len(op) == 9150
        assert rows_of(op)[:2] == [pytest.approx((0.5183, 0.5041, 0.5), rel=1e-6),
                                   pytest.approx((0.46255, 0.57155, 0.25), rel=1e-6)]
        assert op.coords.dtype == np.float64
