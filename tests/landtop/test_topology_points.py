"""viacomplex.topology.overlap_points / OverlapPoints: the TO landscape point set.

Legacy: landtop.f90:381-405 (RULE-029). One point per ordered pair with TO > 0, at the midpoint of
the two nodes, value TO. Each unordered pair therefore appears twice (kept on purpose: both copies
sit at the same place with the same value). Only (x, y, TO) reach landdata_top; RULE-026's kviz and
RULE-027's clustering/ligmat are computed by v1.0 and never used, so they are not part of the output.
"""

from __future__ import annotations

import dataclasses

import numpy as np
import pytest

from .helpers import direct_network, make_network
from viacomplex.topology import OverlapPoints, overlap_pairs, overlap_points


class TestRuleCard:
    def test_rule029_rule_card_two_points_of_value_half_at_the_midpoint(self, tmp_path):
        # A(0,0), B(1,1) with TO(A,B) = 0.5: A and B unlinked, both linked to H only (l=1, k=1)
        net = make_network(tmp_path, [("A", "H"), ("B", "H")], [("A", 0, 0), ("B", 1, 1), ("H", 0, 1)])
        op = overlap_points(net, compat_v1=True)
        ab = [k for k, (i, j) in enumerate(op.pairs.tolist()) if {i, j} == {0, 1}]
        assert len(ab) == 2
        for k in ab:
            assert op.coords[k].tolist() == pytest.approx([0.5, 0.5])
            assert op.value[k] == pytest.approx(0.5)


class TestOverlapPoints:
    def test_rule029_triangle_with_pendant_coords_values_pairs(self, tmp_path):
        net = make_network(tmp_path, [("A", "B"), ("B", "C"), ("C", "A"), ("A", "D")],
                           [("A", 0.2, 0.2), ("B", 0.6, 0.2), ("C", 0.4, 0.6), ("D", 0.1, 0.5)])
        op = overlap_points(net, compat_v1=True)
        assert len(op) == 12
        assert op.pairs.tolist() == [[0, 1], [0, 2], [0, 3], [1, 0], [1, 2], [1, 3],
                                     [2, 0], [2, 1], [2, 3], [3, 0], [3, 1], [3, 2]]
        # values from fixtures/oracle/triangle_pendant/points.dat
        want = [(0.4, 0.2, 1), (0.3, 0.4, 1), (0.15, 0.35, 1), (0.4, 0.2, 1), (0.5, 0.4, 1),
                (0.35, 0.35, 0.5), (0.3, 0.4, 1), (0.5, 0.4, 1), (0.25, 0.55, 0.5), (0.15, 0.35, 1),
                (0.35, 0.35, 0.5), (0.25, 0.55, 0.5)]
        got = [(float(x), float(y), float(v)) for (x, y), v in zip(op.coords, op.value)]
        assert got == [pytest.approx(w, rel=1e-12) for w in want]

    def test_rule029_pairs_and_values_equal_overlap_pairs(self):
        net = direct_network(6, [(0, 1), (1, 2), (2, 3), (3, 0), (4, 2)],
                             coords=[[0.1, 0.9], [0.3, 0.2], [0.5, 0.5], [0.7, 0.1], [0.9, 0.6], [0.4, 0.4]])
        op = overlap_points(net, compat_v1=True)
        pairs, to = overlap_pairs(net)
        assert np.array_equal(op.pairs, pairs)
        assert np.array_equal(op.value, to)

    def test_rule029_coords_are_exact_midpoints_of_the_pair(self):
        coords = np.array([[0.1234, 0.9876], [0.5555, 0.1111], [0.3333, 0.7777], [0.0001, 0.9999]])
        net = direct_network(4, [(0, 1), (1, 2), (2, 3)], coords=coords)
        op = overlap_points(net, compat_v1=True)
        for (i, j), c in zip(op.pairs.tolist(), op.coords):
            assert c.tolist() == pytest.approx(((coords[i] + coords[j]) / 2).tolist(), rel=1e-15)

    def test_rule029_every_unordered_pair_appears_twice_same_place_same_value(self):
        net = direct_network(5, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)],
                             coords=[[0, 0], [1, 0], [1, 1], [0, 1], [0.5, 2]])
        op = overlap_points(net, compat_v1=True)
        seen: dict[frozenset, list[int]] = {}
        for k, (i, j) in enumerate(op.pairs.tolist()):
            seen.setdefault(frozenset((i, j)), []).append(k)
        assert all(len(v) == 2 for v in seen.values())
        for a, b in seen.values():
            assert op.coords[a].tolist() == op.coords[b].tolist()
            assert op.value[a] == op.value[b]
        assert len(op) == 2 * len(seen) == 20      # C5: every pair within distance 2

    def test_rule029_coordinates_need_not_be_in_unit_square(self):
        # stab_network.net uses pixel-like coordinates (e.g. 299.1, 239.82)
        net = direct_network(2, [(0, 1)], coords=[[299.1, 239.82], [570.24, 228.72]])
        op = overlap_points(net, compat_v1=True)
        assert op.coords.shape == (2, 2)
        for c in op.coords.tolist():
            assert c == pytest.approx([434.67, 234.27])

    def test_rule029_shapes_and_len(self):
        op = overlap_points(direct_network(3, [(0, 1), (1, 2)], coords=[[0, 0], [1, 0], [2, 0]]))
        assert len(op) == 3                                   # Q5: 3 pairs once (v1.0: 6)
        assert op.coords.shape == (3, 2)
        assert op.value.shape == (3,)
        assert op.pairs.shape == (3, 2)


class TestEmpty:
    def test_rule010_rule029_self_loops_only_gives_empty_point_set(self, tmp_path):
        # v1.0 hands n=0 to landdata_top here (fixtures/oracle/selfloops_only)
        net = make_network(tmp_path, [("A", "A"), ("B", "B")], [("A", 0.1, 0.1), ("B", 0.9, 0.9)])
        op = overlap_points(net, compat_v1=True)
        assert len(op) == 0
        assert op.coords.shape == (0, 2)
        assert op.value.shape == (0,)
        assert op.pairs.shape == (0, 2)


class TestDataclass:
    def test_rule029_overlap_points_is_a_frozen_dataclass(self):
        op = overlap_points(direct_network(2, [(0, 1)], coords=[[0, 0], [1, 1]]))
        assert isinstance(op, OverlapPoints)
        assert dataclasses.is_dataclass(op)
        with pytest.raises(dataclasses.FrozenInstanceError):
            op.value = np.zeros(2)

    def test_rule026_rule027_output_carries_only_coords_value_pairs(self):
        # kviz (RULE-026) and clustering/ligmat (RULE-027) were never used by v1.0: not migrated
        # (plus the layout flag added after the architecture review, L3 / D-20a)
        assert {f.name for f in dataclasses.fields(OverlapPoints)} == {"coords", "value", "pairs",
                                                                       "ordered_pairs"}
