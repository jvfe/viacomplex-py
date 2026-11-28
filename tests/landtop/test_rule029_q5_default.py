"""Brief Q5 fixes RULE-029: in default mode each node pair with TO > 0 gives ONE landscape point.

v1.0 emitted one point per ordered pair, so every pair twice at the same place with the same
value; `compat_v1=True` keeps that for the equivalence proof (test_compat_*, test_oracle_live).
"""
from __future__ import annotations

import numpy as np
import pytest

from viacomplex.land import load_builtin_model
from viacomplex.topology import overlap_pairs, overlap_points


def _cases():
    net, _ = load_builtin_model("symbol")
    return [("builtin", net)]


@pytest.mark.parametrize("name,net", _cases())
def test_q5_rule029_default_is_compat_restricted_to_i_lt_j(name, net):
    new, old = overlap_points(net), overlap_points(net, compat_v1=True)
    once = old.pairs[:, 0] < old.pairs[:, 1]
    assert np.array_equal(new.pairs, old.pairs[once])
    assert np.array_equal(new.value, old.value[once])
    assert np.array_equal(new.coords, old.coords[once])
    assert len(new) * 2 == len(old)


def test_q5_rule029_builtin_model_has_4575_pairs_once():
    net, _ = load_builtin_model("symbol")
    op = overlap_points(net)
    assert len(op) == 4575
    assert (op.pairs[:, 0] < op.pairs[:, 1]).all()
    keys = op.pairs[:, 0] * len(net.nodes) + op.pairs[:, 1]
    assert (np.diff(keys) > 0).all()                      # row-major, no repeats


def test_q5_rule029_each_unordered_pair_once_with_its_to():
    net, _ = load_builtin_model("symbol")
    op = overlap_points(net)
    pairs, to = overlap_pairs(net)
    full = {(int(i), int(j)): v for (i, j), v in zip(pairs.tolist(), to.tolist())}
    for (i, j), v in zip(op.pairs.tolist(), op.value.tolist()):
        assert full[(i, j)] == v == full[(j, i)]           # TO is symmetric, so nothing is lost
    assert len({frozenset(p) for p in op.pairs.tolist()}) == len(op)
