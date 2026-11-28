"""viacomplex.land.landscape_points: node signals, link points, build modes, unmatched nodes.

Legacy: landsub.f90:406-458 (node signals), 526-536 (links), 550-578 (build).
  RULE-009 (marked WRONG for unmatched nodes) node signal = mean over probes whose gene ID equals
           the node's ID exactly. Q2i: unmatched nodes and every link touching one are EXCLUDED and
           listed in not_found. compat_v1 keeps them with exp 0, ctr 0 (samp 2) / 1 (samp 1).
  RULE-011 link = endpoint midpoint; exp and ctr = endpoint means
  RULE-012 build node / edge / edgenode (nodes then links)
  RULE-054 samples=1: column 0 only, ctr = 1.0; samples=2 needs two signal columns
  RULE-055 user network: gene_ids = network.nodes
  RULE-001/Q5 no 40-character truncation
"""

from __future__ import annotations

from dataclasses import FrozenInstanceError

import numpy as np
import pytest

from .helpers import expr_text, medusa_text, rows_of, write
from viacomplex.io import read_expression
from viacomplex.land import LandscapePoints, landscape_points
from viacomplex.network import read_network


def setup(tmp_path, edges, nodes, rows, *, samples=2, header="ID Gene SampleA SampleB"):
    net = read_network(write(tmp_path / "net.dat", medusa_text(edges, nodes)))
    expr = read_expression(write(tmp_path / "expr.dat", expr_text(rows, header)), samples=samples)
    return net, expr


def pts(net, expr, **kw) -> LandscapePoints:
    return landscape_points(net, net.nodes, expr, **kw)


# RULE-009 card / RULE-011 card: RFC2 (50,130)+(70,110) -> (60,120); link midpoint and means
RFC = dict(edges=[("RFC2", "XPC")], nodes=[("RFC2", 0.2, 0.4), ("XPC", 0.6, 0.8)],
           rows=[("p1", "RFC2", 50, 130), ("p2", "RFC2", 70, 110), ("p3", "XPC", 300, 150)])


class TestNodeSignals:
    def test_rule009_card_example_mean_over_two_probes(self, tmp_path):
        net, expr = setup(tmp_path, **RFC)
        lp = pts(net, expr, build="node")
        assert rows_of(lp)[0] == pytest.approx((0.2, 0.4, 60.0, 120.0))
        assert lp.not_found == ()

    def test_rule011_card_link_midpoint_and_signal_means(self, tmp_path):
        net, expr = setup(tmp_path, edges=[("A", "B")], nodes=[("A", 0.2, 0.4), ("B", 0.6, 0.8)],
                          rows=[("p1", "A", 100, 50), ("p2", "B", 300, 150)])
        lp = pts(net, expr, build="edge")
        assert rows_of(lp) == [pytest.approx((0.4, 0.6, 200.0, 100.0))]
        assert lp.kind == ("link",)

    def test_rule009_three_probe_mean_and_probe_order_irrelevant(self, tmp_path):
        rows = [("p1", "X", 7.5, 2.5), ("p9", "Y", 1, 1), ("p2", "X", 8.5, 3.5), ("p3", "X", 9.5, 4.5)]
        net, expr = setup(tmp_path, [("X", "Y")], [("X", 0, 0), ("Y", 1, 1)], rows)
        lp = pts(net, expr, build="node")
        assert rows_of(lp)[0][2:] == pytest.approx((8.5, 3.5))

    def test_rule009_match_is_case_sensitive(self, tmp_path):
        rows = [("p1", "ABC", 1, 2), ("p2", "Abc", 30, 40)]
        net, expr = setup(tmp_path, [("abc", "Abc")], [("abc", 0, 0), ("Abc", 1, 1)], rows)
        lp = pts(net, expr, build="node")
        assert lp.not_found == ("abc",)
        assert rows_of(lp) == [pytest.approx((1.0, 1.0, 30.0, 40.0))]

    def test_rule001_no_truncation_ids_equal_in_first_40_characters_do_not_match(self, tmp_path):
        node = "G" * 40 + "Z"
        rows = [("p1", "G" * 40 + "X", 10, 20), ("p2", "B", 1, 2)]
        net, expr = setup(tmp_path, [(node, "B")], [(node, 0.1, 0.2), ("B", 0.3, 0.4)], rows)
        lp = pts(net, expr, build="node")
        # v1.0 (character*40) matched here and gave (10, 20) (pinned live in test_oracle_live)
        assert lp.not_found == (node,)
        assert rows_of(lp) == [pytest.approx((0.3, 0.4, 1.0, 2.0))]

    def test_rule001_long_ids_match_when_equal_in_full(self, tmp_path):
        node = "L" * 60
        net, expr = setup(tmp_path, [(node, "B")], [(node, 0, 0), ("B", 1, 1)],
                          [("p1", node, 5, 6), ("p2", "B", 1, 2)])
        lp = pts(net, expr, build="node")
        assert lp.not_found == () and rows_of(lp)[0][2:] == pytest.approx((5.0, 6.0))

    def test_rule009_probe_id_column_is_not_used_for_matching(self, tmp_path):
        # the node name equals a probe ID only, not a gene ID
        net, expr = setup(tmp_path, [("p1", "B")], [("p1", 0, 0), ("B", 1, 1)],
                          [("p1", "B", 3, 4)])
        assert pts(net, expr, build="node").not_found == ("p1",)


class TestSampleModes:
    ROWS = [("p1", "A", 10, 20), ("p2", "A", 30, 60), ("p3", "C", 50, 60)]
    EDGES = [("A", "B"), ("B", "C"), ("C", "A")]
    NODES = [("A", 0.1, 0.2), ("B", 0.3, 0.5), ("C", 0.7, 0.9)]

    def test_rule054_one_sample_ctr_is_1_and_second_column_ignored(self, tmp_path):
        net, expr = setup(tmp_path, self.EDGES, self.NODES, self.ROWS, samples=1)
        lp = pts(net, expr, samples=1, build="node")
        assert rows_of(lp) == [pytest.approx((0.1, 0.2, 20.0, 1.0)), pytest.approx((0.7, 0.9, 50.0, 1.0))]
        assert lp.not_found == ("B",)

    def test_rule054_one_sample_reads_only_column_0_of_a_two_column_expression(self, tmp_path):
        net, expr = setup(tmp_path, self.EDGES, self.NODES, self.ROWS, samples=2)
        lp = pts(net, expr, samples=1, build="node")
        assert [r[2:] for r in rows_of(lp)] == [pytest.approx((20.0, 1.0)), pytest.approx((50.0, 1.0))]

    def test_rule054_one_sample_links_have_ctr_1(self, tmp_path):
        net, expr = setup(tmp_path, self.EDGES, self.NODES, self.ROWS, samples=1)
        lp = pts(net, expr, samples=1, build="edge")
        # only C-A has both ends matched: exp (50 + 20)/2
        assert rows_of(lp) == [pytest.approx((0.4, 0.55, 35.0, 1.0))]

    def test_rule054_two_samples_with_a_one_column_expression_is_a_value_error(self, tmp_path):
        net, expr = setup(tmp_path, self.EDGES, self.NODES, [r[:3] for r in self.ROWS], samples=1,
                          header="ID Gene SampleA")
        assert expr.signals.shape[1] == 1
        with pytest.raises(ValueError):
            pts(net, expr, samples=2)

    def test_rule041_default_samples_is_2(self, tmp_path):
        net, expr = setup(tmp_path, self.EDGES, self.NODES, self.ROWS)
        lp = pts(net, expr, build="node")
        assert rows_of(lp)[0][2:] == pytest.approx((20.0, 40.0))


class TestBuild:
    EDGES = [("A", "B"), ("C", "D"), ("B", "A"), ("A", "A"), ("C", "D"), ("B", "C")]
    NODES = [("A", 0.1, 0.2), ("B", 0.3, 0.5), ("C", 0.7, 0.9), ("D", 0.2, 0.8)]
    ROWS = [("p1", "A", 10, 20), ("p2", "B", 30, 40), ("p3", "C", 50, 60), ("p4", "D", 70, 80)]

    def test_rule012_node_build_gives_nodes_in_network_order(self, tmp_path):
        net, expr = setup(tmp_path, self.EDGES, self.NODES, self.ROWS)
        lp = pts(net, expr, build="node")
        assert rows_of(lp) == [pytest.approx(r) for r in
                               [(0.1, 0.2, 10, 20), (0.3, 0.5, 30, 40), (0.7, 0.9, 50, 60), (0.2, 0.8, 70, 80)]]
        assert lp.kind == ("node",) * 4

    def test_rule012_rule010_edge_build_gives_links_in_dedup_order(self, tmp_path):
        net, expr = setup(tmp_path, self.EDGES, self.NODES, self.ROWS)
        lp = pts(net, expr, build="edge")
        # links: (B,A), (C,D), (B,C)
        assert rows_of(lp) == [pytest.approx(r) for r in
                               [(0.2, 0.35, 20, 30), (0.45, 0.85, 60, 70), (0.5, 0.7, 40, 50)]]
        assert lp.kind == ("link",) * 3

    def test_rule012_edgenode_is_nodes_then_links(self, tmp_path):
        net, expr = setup(tmp_path, self.EDGES, self.NODES, self.ROWS)
        en = pts(net, expr, build="edgenode")
        assert rows_of(en) == rows_of(pts(net, expr, build="node")) + rows_of(pts(net, expr, build="edge"))
        assert en.kind == ("node",) * 4 + ("link",) * 3

    def test_rule012_default_build_is_edgenode(self, tmp_path):
        net, expr = setup(tmp_path, self.EDGES, self.NODES, self.ROWS)
        assert len(pts(net, expr).kind) == 7

    @pytest.mark.parametrize("bad", ["nodes", "Edge", "", "edge+node", "all"])
    def test_rule045_unknown_build_is_a_value_error(self, tmp_path, bad):
        net, expr = setup(tmp_path, self.EDGES, self.NODES, self.ROWS)
        with pytest.raises(ValueError):
            pts(net, expr, build=bad)

    def test_result_shapes_dtypes_and_frozen(self, tmp_path):
        net, expr = setup(tmp_path, self.EDGES, self.NODES, self.ROWS)
        lp = pts(net, expr)
        assert np.asarray(lp.coords).shape == (7, 2) and np.asarray(lp.coords).dtype == np.float64
        assert np.asarray(lp.exp).shape == (7,) and np.asarray(lp.ctr).shape == (7,)
        assert np.asarray(lp.exp).dtype == np.float64
        assert isinstance(lp.kind, tuple) and isinstance(lp.not_found, tuple)
        with pytest.raises((FrozenInstanceError, AttributeError)):
            lp.kind = ()


class TestUnmatchedDefault:
    """Q2i: unmatched nodes and every link with an unmatched endpoint are excluded."""

    EDGES = [("TP53", "BRCA1"), ("BRCA1", "XPC"), ("XPC", "NOPE1"), ("NOPE1", "NOPE2"), ("NOPE2", "TP53")]
    NODES = [("TP53", 0.1, 0.1), ("NOPE1", 0.9, 0.9), ("BRCA1", 0.3, 0.3), ("NOPE2", 0.5, 0.1), ("XPC", 0.7, 0.5)]
    ROWS = [("p1", "TP53", 10, 20), ("p2", "BRCA1", 30, 40), ("p3", "XPC", 50, 60)]

    def test_q2i_unmatched_nodes_excluded_and_listed_in_node_order(self, tmp_path):
        net, expr = setup(tmp_path, self.EDGES, self.NODES, self.ROWS)
        lp = pts(net, expr, build="node")
        assert lp.not_found == ("NOPE1", "NOPE2")
        assert rows_of(lp) == [pytest.approx(r) for r in
                               [(0.1, 0.1, 10, 20), (0.3, 0.3, 30, 40), (0.7, 0.5, 50, 60)]]

    def test_q2i_links_with_an_unmatched_endpoint_excluded(self, tmp_path):
        net, expr = setup(tmp_path, self.EDGES, self.NODES, self.ROWS)
        lp = pts(net, expr, build="edge")
        assert rows_of(lp) == [pytest.approx((0.2, 0.2, 20, 30)), pytest.approx((0.5, 0.4, 40, 50))]
        assert lp.not_found == ("NOPE1", "NOPE2")

    def test_q2i_edgenode_counts(self, tmp_path):
        net, expr = setup(tmp_path, self.EDGES, self.NODES, self.ROWS)
        lp = pts(net, expr)
        assert lp.kind == ("node",) * 3 + ("link",) * 2

    def test_q2i_no_match_at_all_gives_zero_points_and_every_id(self, tmp_path):
        net, expr = setup(tmp_path, self.EDGES, self.NODES, [("p1", "Q", 1, 2)])
        lp = pts(net, expr)
        assert len(lp.kind) == 0 and np.asarray(lp.coords).reshape(-1, 2).shape == (0, 2)
        assert lp.not_found == ("TP53", "NOPE1", "BRCA1", "NOPE2", "XPC")

    def test_q2i_one_sample_mode_excludes_too(self, tmp_path):
        net, expr = setup(tmp_path, self.EDGES, self.NODES, self.ROWS, samples=1)
        lp = pts(net, expr, samples=1)
        assert len(lp.kind) == 5 and all(c == 1.0 for c in lp.ctr)

    def test_rule009_matched_node_with_zero_signal_is_kept(self, tmp_path):
        # exclusion depends on matching, never on the value
        net, expr = setup(tmp_path, [("A", "B")], [("A", 0, 0), ("B", 1, 1)],
                          [("p1", "A", 0, 0), ("p2", "B", 0, 0)])
        lp = pts(net, expr)
        assert len(lp.kind) == 3 and lp.not_found == ()


class TestCompatV1:
    """compat_v1 reproduces v1.0: unmatched nodes kept at exp 0 / ctr 0 (samp 2) or 1 (samp 1)."""

    def test_rule009_compat_unmatched_kept_with_zero_signals(self, tmp_path):
        net, expr = setup(tmp_path, TestUnmatchedDefault.EDGES, TestUnmatchedDefault.NODES,
                          TestUnmatchedDefault.ROWS)
        lp = pts(net, expr, compat_v1=True)
        assert rows_of(lp) == [pytest.approx(r) for r in [
            (0.1, 0.1, 10, 20), (0.9, 0.9, 0, 0), (0.3, 0.3, 30, 40), (0.5, 0.1, 0, 0), (0.7, 0.5, 50, 60),
            (0.2, 0.2, 20, 30), (0.5, 0.4, 40, 50), (0.8, 0.7, 25, 30), (0.7, 0.5, 0, 0), (0.3, 0.1, 5, 10)]]
        assert lp.not_found == ("NOPE1", "NOPE2")

    def test_rule009_compat_one_sample_unmatched_ctr_is_1(self, tmp_path):
        net, expr = setup(tmp_path, TestUnmatchedDefault.EDGES, TestUnmatchedDefault.NODES,
                          TestUnmatchedDefault.ROWS, samples=1)
        lp = pts(net, expr, samples=1, compat_v1=True, build="node")
        assert [r[2:] for r in rows_of(lp)] == [pytest.approx(v) for v in
                                                [(10, 1), (0, 1), (30, 1), (0, 1), (50, 1)]]

    def test_compat_equals_default_when_every_node_matches(self, tmp_path):
        net, expr = setup(tmp_path, TestBuild.EDGES, TestBuild.NODES, TestBuild.ROWS)
        for b in ("node", "edge", "edgenode"):
            d, c = pts(net, expr, build=b), pts(net, expr, build=b, compat_v1=True)
            assert rows_of(d) == rows_of(c) and d.kind == c.kind and d.not_found == c.not_found == ()


class TestGeneIds:
    def test_rule055_gene_ids_argument_decides_matching_not_node_names(self, tmp_path):
        # built-in model style: node labels "1","2", gene IDs passed separately
        net, expr = setup(tmp_path, [("1", "2")], [("1", 0, 0), ("2", 1, 1)],
                          [("p1", "AIFM1", 4, 8), ("p2", "1", 99, 99)])
        lp = landscape_points(net, ("AIFM1", "AKT1"), expr, build="node")
        assert rows_of(lp) == [pytest.approx((0.0, 0.0, 4.0, 8.0))]
        assert lp.not_found == ("AKT1",)

    def test_rule009_two_nodes_sharing_a_gene_id_both_match(self, tmp_path):
        net, expr = setup(tmp_path, [("1", "2")], [("1", 0, 0), ("2", 1, 1)], [("p1", "G", 4, 8)])
        lp = landscape_points(net, ("G", "G"), expr, build="edgenode")
        assert [r[2:] for r in rows_of(lp)] == [pytest.approx((4, 8))] * 3

    def test_rule068_not_found_lists_duplicate_unmatched_ids_once_per_node(self, tmp_path):
        net, expr = setup(tmp_path, [("1", "2")], [("1", 0, 0), ("2", 1, 1), ("3", 2, 2)],
                          [("p1", "G", 4, 8)])
        lp = landscape_points(net, ("X", "G", "X"), expr, build="node")
        assert lp.not_found == ("X", "X")
