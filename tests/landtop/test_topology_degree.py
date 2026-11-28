"""viacomplex.topology.adjacency / degrees.

Legacy: landtop.f90:206-242 (RULE-010 de-duplication, shared with land), 278-284 (RULE-025
conec(i) = number of de-duplicated link endpoints equal to i).
"""

from __future__ import annotations

import numpy as np
import pytest
import scipy.sparse

from .helpers import direct_network, make_network
from viacomplex.topology import adjacency, degrees

TRI_NODES = [("A", 0.2, 0.2), ("B", 0.6, 0.2), ("C", 0.4, 0.6), ("D", 0.1, 0.5)]


class TestDegrees:
    def test_rule025_rule_card_triangle_every_degree_is_2(self, tmp_path):
        net = make_network(tmp_path, [("A", "B"), ("A", "C"), ("B", "C")],
                           [("A", 0, 0), ("B", 1, 0), ("C", 0, 1)])
        assert degrees(net).tolist() == [2, 2, 2]

    def test_rule025_triangle_with_pendant(self, tmp_path):
        net = make_network(tmp_path, [("A", "B"), ("B", "C"), ("C", "A"), ("A", "D")], TRI_NODES)
        assert degrees(net).tolist() == [3, 2, 2, 1]

    def test_rule025_order_follows_network_nodes_not_edge_order(self, tmp_path):
        # nodes declared D, C, B, A; edges mention A first
        net = make_network(tmp_path, [("A", "B"), ("B", "C"), ("C", "A"), ("A", "D")], TRI_NODES[::-1])
        assert net.nodes == ("D", "C", "B", "A")
        assert degrees(net).tolist() == [1, 2, 2, 3]

    def test_rule025_isolated_node_has_degree_0(self, tmp_path):
        net = make_network(tmp_path, [("A", "B")], [("A", 0, 0), ("Z", 5, 5), ("B", 1, 1)])
        assert degrees(net).tolist() == [1, 0, 1]

    def test_rule010_rule025_duplicates_reversed_edges_and_self_loops_count_once_or_never(self, tmp_path):
        # links after de-dup: A-B, C-D, E-B, D-B (fixtures/synthetic/dedup_selfloops)
        edges = [("A", "B"), ("B", "A"), ("A", "B"), ("C", "C"), ("B", "D"), ("D", "C"), ("C", "D"),
                 ("A", "A"), ("E", "B"), ("D", "B"), ("E", "E")]
        net = make_network(tmp_path, edges, [(n, 0.1 * i, 0.1) for i, n in enumerate("ABCDE")])
        assert degrees(net).tolist() == [1, 3, 1, 2, 1]

    def test_rule010_rule025_self_loop_only_node_has_degree_0(self, tmp_path):
        net = make_network(tmp_path, [("A", "A"), ("A", "B")], [("A", 0, 0), ("B", 1, 1)])
        assert degrees(net).tolist() == [1, 1]

    def test_rule025_dtype_is_int64_and_length_is_node_count(self):
        d = degrees(direct_network(5, [(0, 1), (1, 2)]))
        assert d.dtype == np.int64
        assert d.shape == (5,)
        assert d.tolist() == [1, 2, 1, 0, 0]

    def test_rule025_star_hub_degree_equals_leaf_count(self):
        d = degrees(direct_network(7, [(0, i) for i in range(1, 7)]))
        assert d.tolist() == [6, 1, 1, 1, 1, 1, 1]

    def test_rule025_complete_graph_k5(self):
        d = degrees(direct_network(5, [(i, j) for i in range(5) for j in range(i + 1, 5)]))
        assert d.tolist() == [4, 4, 4, 4, 4]


class TestAdjacency:
    def test_rule025_adjacency_is_csr_array_symmetric_0_1(self, tmp_path):
        net = make_network(tmp_path, [("A", "B"), ("B", "C"), ("C", "A"), ("A", "D")], TRI_NODES)
        a = adjacency(net)
        assert isinstance(a, scipy.sparse.csr_array)
        assert a.shape == (4, 4)
        assert a.toarray().tolist() == [[0, 1, 1, 1],
                                        [1, 0, 1, 0],
                                        [1, 1, 0, 0],
                                        [1, 0, 0, 0]]

    def test_rule010_adjacency_is_0_1_after_duplicates_and_has_empty_diagonal(self, tmp_path):
        net = make_network(tmp_path, [("A", "B"), ("B", "A"), ("A", "B"), ("A", "A"), ("B", "C")],
                           [("A", 0, 0), ("B", 1, 0), ("C", 0, 1)])
        a = adjacency(net).toarray()
        assert a.tolist() == [[0, 1, 0], [1, 0, 1], [0, 1, 0]]

    def test_rule025_degree_equals_adjacency_row_sum(self):
        net = direct_network(6, [(0, 1), (2, 1), (3, 4), (0, 4), (4, 1)])
        a = adjacency(net).toarray()
        assert np.array_equal(a, a.T)
        assert degrees(net).tolist() == a.sum(axis=1).tolist() == [2, 3, 1, 1, 3, 0]

    def test_adjacency_of_a_network_with_no_links_is_all_zero(self, tmp_path):
        net = make_network(tmp_path, [("A", "A"), ("B", "B")], [("A", 0, 0), ("B", 1, 1)])
        assert net.links == ()
        assert adjacency(net).shape == (2, 2)
        assert adjacency(net).toarray().sum() == 0
        assert degrees(net).tolist() == [0, 0]

    @pytest.mark.parametrize("orient", [0, 1])
    def test_rule025_link_orientation_does_not_matter(self, orient):
        links = [(0, 1), (1, 2)] if orient == 0 else [(1, 0), (2, 1)]
        net = direct_network(3, links)
        assert adjacency(net).toarray().tolist() == [[0, 1, 0], [1, 0, 1], [0, 1, 0]]
