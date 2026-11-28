"""viacomplex.topology.overlap_pairs: the topological overlap (Ravasz) of every ordered pair.

Legacy: landtop.f90:351-391.
  RULE-028 TO(i,j) = (l_ij + a_ij) / (min(k_i, k_j) + 1 - a_ij), TO(i,i) = 0
  RULE-029 only TO > 0 is emitted; the loop is row-major (i ascending, then j ascending), so every
           unordered pair appears twice: (i, j) and later (j, i)
Hand-computed values; the frozen/live oracle comparisons are in test_compat_*.py/test_oracle_live.py.
"""

from __future__ import annotations

from fractions import Fraction

import numpy as np
import pytest

from .helpers import direct_network, make_network
from viacomplex.topology import overlap_pairs


def as_dict(net) -> dict[tuple[int, int], float]:
    pairs, to = overlap_pairs(net)
    return {(int(i), int(j)): float(v) for (i, j), v in zip(pairs, to)}


class TestRuleCardExamples:
    def test_rule028_linked_k3_k4_two_shared_neighbours_gives_1(self):
        # i=0 linked to j=1; shared s1=2, s2=3; j also has t=4.  k_i = 3, k_j = 4, l = 2, a = 1
        net = direct_network(5, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (1, 4)])
        d = as_dict(net)
        assert d[(0, 1)] == pytest.approx(1.0)          # (2 + 1) / (3 + 1 - 1)
        assert d[(1, 0)] == pytest.approx(1.0)

    def test_rule028_not_linked_k2_k5_one_shared_neighbour_gives_one_third(self):
        # i=0: neighbours s=2, u=3 (k=2); j=1: neighbours s=2, v=4..7 (k=5); not linked
        net = direct_network(8, [(0, 2), (0, 3), (1, 2), (1, 4), (1, 5), (1, 6), (1, 7)])
        d = as_dict(net)
        assert d[(0, 1)] == pytest.approx(1 / 3)        # (1 + 0) / (2 + 1 - 0)
        assert d[(1, 0)] == pytest.approx(1 / 3)


class TestHandComputed:
    def test_rule028_rule029_triangle_with_pendant_full_list_in_row_major_order(self, tmp_path):
        # A-B, B-C, C-A, A-D: k = 3, 2, 2, 1.  Linked pairs: TO = (l+1)/min(k) = 1.
        # B-D and C-D share A: 1/(1+1) = 0.5.  Every pair is within distance 2: 12 points.
        net = make_network(tmp_path, [("A", "B"), ("B", "C"), ("C", "A"), ("A", "D")],
                           [("A", 0.2, 0.2), ("B", 0.6, 0.2), ("C", 0.4, 0.6), ("D", 0.1, 0.5)])
        pairs, to = overlap_pairs(net)
        assert pairs.tolist() == [[0, 1], [0, 2], [0, 3], [1, 0], [1, 2], [1, 3],
                                  [2, 0], [2, 1], [2, 3], [3, 0], [3, 1], [3, 2]]
        assert to.tolist() == pytest.approx([1, 1, 1, 1, 1, 0.5, 1, 1, 0.5, 1, 0.5, 0.5])

    def test_rule028_star_hub_leaf_1_and_leaf_leaf_one_half(self):
        net = direct_network(4, [(0, 1), (0, 2), (0, 3)])
        d = as_dict(net)
        # hub-leaf: l=0, a=1, min k = 1: 1/1.  leaf-leaf: l=1 (the hub), a=0, min k = 1: 1/2
        assert d == pytest.approx({(0, 1): 1, (0, 2): 1, (0, 3): 1, (1, 0): 1, (1, 2): 0.5, (1, 3): 0.5,
                                   (2, 0): 1, (2, 1): 0.5, (2, 3): 0.5, (3, 0): 1, (3, 1): 0.5, (3, 2): 0.5})

    def test_rule028_complete_k5_every_pair_is_1(self):
        net = direct_network(5, [(i, j) for i in range(5) for j in range(i + 1, 5)])
        pairs, to = overlap_pairs(net)
        assert len(pairs) == 20                          # 5 * 4 ordered pairs
        assert to.tolist() == pytest.approx([1.0] * 20)  # (3 + 1) / (4 + 1 - 1)

    def test_rule028_single_link_is_1(self):
        pairs, to = overlap_pairs(direct_network(2, [(0, 1)]))
        assert pairs.tolist() == [[0, 1], [1, 0]]
        assert to.tolist() == pytest.approx([1.0, 1.0])

    def test_rule028_path_of_four_values(self):
        # 0-1-2-3: k = 1,2,2,1
        # (0,1): l0 a1 min1 -> 1;   (0,2): l1 a0 min1 -> 1/2;  (0,3): l0 a0 -> excluded
        # (1,2): l0 a1 min2 -> 1/2; (1,3): l1 a0 min1 -> 1/2;  (2,3): l0 a1 min1 -> 1
        d = as_dict(direct_network(4, [(0, 1), (1, 2), (2, 3)]))
        assert d == pytest.approx({(0, 1): 1, (0, 2): 0.5, (1, 0): 1, (1, 2): 0.5, (1, 3): 0.5,
                                   (2, 0): 0.5, (2, 1): 0.5, (2, 3): 1, (3, 1): 0.5, (3, 2): 1})

    def test_rule028_linked_pair_with_no_shared_neighbour_and_large_degrees(self):
        # 0 and 1 linked, each with 3 private leaves: k = 4, 4; l = 0: 1 / (4 + 1 - 1) = 1/4
        net = direct_network(8, [(0, 1), (0, 2), (0, 3), (0, 4), (1, 5), (1, 6), (1, 7)])
        assert as_dict(net)[(0, 1)] == pytest.approx(0.25)

    def test_rule028_two_unlinked_hubs_sharing_three_leaves(self):
        # 0 and 1 share 2, 3, 4; 0 also has 5: k = 4, 3; l = 3, a = 0: 3 / (3 + 1) = 3/4
        net = direct_network(6, [(0, 2), (0, 3), (0, 4), (0, 5), (1, 2), (1, 3), (1, 4)])
        assert as_dict(net)[(0, 1)] == pytest.approx(0.75)

    def test_rule010_rule028_dedup_feeds_the_formula(self, tmp_path):
        # fixtures/synthetic/dedup_selfloops: links A-B, C-D, E-B, D-B; k = 1, 3, 1, 2, 1
        edges = [("A", "B"), ("B", "A"), ("A", "B"), ("C", "C"), ("B", "D"), ("D", "C"), ("C", "D"),
                 ("A", "A"), ("E", "B"), ("D", "B"), ("E", "E")]
        net = make_network(tmp_path, edges, [(n, 0.1 * i, 0.1) for i, n in enumerate("ABCDE")])
        d = as_dict(net)
        half, one = 0.5, 1.0
        assert d == pytest.approx({
            (0, 1): one, (0, 3): half, (0, 4): half,
            (1, 0): one, (1, 2): half, (1, 3): half, (1, 4): one,
            (2, 1): half, (2, 3): one,
            (3, 0): half, (3, 1): half, (3, 2): one, (3, 4): half,
            (4, 0): half, (4, 1): one, (4, 3): half})


class TestExclusionsAndShape:
    def test_rule028_diagonal_is_never_emitted(self):
        pairs, _ = overlap_pairs(direct_network(5, [(i, j) for i in range(5) for j in range(i + 1, 5)]))
        assert all(i != j for i, j in pairs.tolist())

    def test_rule028_rule029_pair_with_no_shared_neighbour_and_no_link_is_left_out(self):
        # two disjoint links 0-1, 2-3: cross pairs have TO = 0
        pairs, _ = overlap_pairs(direct_network(4, [(0, 1), (2, 3)]))
        assert pairs.tolist() == [[0, 1], [1, 0], [2, 3], [3, 2]]

    def test_rule028_isolated_node_never_appears(self):
        pairs, _ = overlap_pairs(direct_network(4, [(0, 1), (1, 3)]))
        assert 2 not in set(pairs.ravel().tolist())

    def test_rule029_no_links_gives_empty_arrays_with_the_right_shapes(self):
        pairs, to = overlap_pairs(direct_network(3, []))
        assert pairs.shape == (0, 2)
        assert to.shape == (0,)

    def test_rule029_dtypes_intp_and_float64(self):
        pairs, to = overlap_pairs(direct_network(3, [(0, 1), (1, 2)]))
        assert pairs.dtype == np.intp
        assert to.dtype == np.float64
        assert pairs.shape == (6, 2) and to.shape == (6,)

    def test_rule029_row_major_order_is_lexicographic(self):
        pairs, _ = overlap_pairs(direct_network(6, [(5, 0), (3, 1), (2, 4), (0, 3), (4, 1)]))
        p = [tuple(x) for x in pairs.tolist()]
        assert p == sorted(p)


class TestPropertiesOnFixedGraphs:
    GRAPHS = {
        "triangle_pendant": (4, [(0, 1), (1, 2), (2, 0), (0, 3)]),
        "star": (6, [(0, i) for i in range(1, 6)]),
        "k5": (5, [(i, j) for i in range(5) for j in range(i + 1, 5)]),
        "two_components_isolated": (7, [(0, 1), (1, 2), (2, 0), (4, 5), (5, 6)]),
        "path5": (5, [(0, 1), (1, 2), (2, 3), (3, 4)]),
    }

    @pytest.mark.parametrize("name", list(GRAPHS))
    def test_rule028_symmetric_bounded_and_even_count(self, name):
        n, links = self.GRAPHS[name]
        d = as_dict(direct_network(n, links))
        assert len(d) % 2 == 0
        for (i, j), v in d.items():
            assert d[(j, i)] == v                       # TO(i,j) == TO(j,i)
            assert 0 < v <= 1

    @pytest.mark.parametrize("name", list(GRAPHS))
    def test_rule028_values_are_exact_ratios_of_small_integers(self, name):
        n, links = self.GRAPHS[name]
        _, to = overlap_pairs(direct_network(n, links))
        for v in to.tolist():
            f = Fraction(v).limit_denominator(n + 1)
            assert float(f) == pytest.approx(v, rel=1e-12, abs=0)
