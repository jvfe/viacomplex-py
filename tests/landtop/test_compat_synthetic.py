"""overlap_points against the frozen v1.0 outputs of fixtures/synthetic/* (fixtures/oracle/*).

Recorded by fixtures/freeze_oracle.py from the instrumented build; test_oracle_live.py checks the
frozen files still equal fresh runs. A missing fixture FAILS. Each case.json names its rules.
"""

from __future__ import annotations

import pytest

from .conftest import frozen, synthetic, synthetic_cases
from .helpers import assert_points_match, header_count, parse_points_dat, rows_of
from viacomplex.network import read_network
from viacomplex.topology import overlap_points


@pytest.mark.parametrize("name", synthetic_cases())
def test_rule025_rule028_rule029_overlap_points_equal_frozen_oracle(name, equivalence):
    meta, path = synthetic(name)
    header, rows = parse_points_dat(frozen(name))
    assert header_count(header) == len(rows)
    net = read_network(path)
    assert net.format == meta["format"]
    assert_points_match(rows_of(overlap_points(net, compat_v1=True)), rows, label=f"{name} ({', '.join(meta['rules'])})")
    equivalence.record()


# Literal spot checks of a few frozen cases, so the expectations are visible in the test.
def test_rule028_rule029_frozen_star_counts_and_values(equivalence):
    _, rows = parse_points_dat(frozen("star"))
    assert len(rows) == 30                                         # 6 * 5 ordered pairs
    assert sorted({r[2] for r in rows}) == [0.5, 1.0]               # leaf-leaf 1/2, hub-leaf 1
    assert sum(r[2] == 1.0 for r in rows) == 10                    # 5 hub-leaf pairs, twice
    equivalence.record()


def test_rule025_rule028_frozen_two_components_isolated_has_no_cross_or_isolated_points(equivalence):
    meta, path = synthetic("two_components_isolated")
    _, rows = parse_points_dat(frozen("two_components_isolated"))
    assert len(rows) == 12      # triangle: 6 ordered pairs; path S-T-U: 6 ordered pairs
    op = overlap_points(read_network(path), compat_v1=True)
    z = read_network(path).nodes.index("Z")
    assert z not in set(op.pairs.ravel().tolist())
    equivalence.record()


def test_rule010_rule029_frozen_selfloops_only_is_empty(equivalence):
    header, rows = parse_points_dat(frozen("selfloops_only"))
    assert header_count(header) == 0 and rows == []
    _, path = synthetic("selfloops_only")
    op = overlap_points(read_network(path), compat_v1=True)
    assert len(op) == 0 and op.coords.shape == (0, 2)
    equivalence.record()


def test_rule010_rule028_frozen_dedup_selfloops_literal_rows(equivalence):
    _, rows = parse_points_dat(frozen("dedup_selfloops"))
    # first row: pair (A, B), A(0.15, 0.25), B(0.45, 0.35), linked, l = 0, min k = 1: TO = 1
    assert rows[0] == pytest.approx((0.3, 0.3, 1.0), rel=1e-6)
    assert len(rows) == 16
    equivalence.record()
