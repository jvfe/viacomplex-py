"""compat_v1 and default mode against the FROZEN instrumented-oracle outputs of fixtures/synthetic/.

Each case directory holds expr.dat, net.dat (absent = built-in model) and case.json (samp, build,
idmode, rules pinned). fixtures/oracle/<case>/ holds what the instrumented v1.0 handed to landdata
(points.dat) and its file_rec.log, recorded by fixtures/freeze_oracle.py. test_oracle_live.py checks
that the frozen files still equal a fresh run.

Cases cover duplicates, reversed duplicates and self-loops (RULE-010), partially matched genes and
multi-probe genes (RULE-009), one-sample mode with 3 and 5 columns (RULE-054), 39/40-character IDs
(no v1.0 truncation at <= 40), case-sensitive matching, CRLF/commas/blank lines/`*EDGES` (RULE-059),
a seeded random network, no match at all, and the built-in model with partial symbol/uniprot data.
  compat:  points equal the oracle (rel 1e-6), not_found equals the oracle's file_rec.log IDs.
  default: points equal the oracle minus unmatched nodes and the links touching them (Q2i).
"""

from __future__ import annotations

import pytest

from .conftest import CODES_COLUMN, synthetic, synthetic_cases, frozen, shipped
from .helpers import (assert_points_match, expected_default_from_oracle, parse_points_dat,
                     parse_record_ids, record_heading, ref_codes_column, ref_dedup, ref_expr_genes,
                     ref_medusa, rows_of)
from viacomplex.io import read_expression
from viacomplex.land import landscape_points, load_builtin_model
from viacomplex.network import read_network

CASES = synthetic_cases()


def run_new(name: str, *, compat: bool):
    meta, expr_path, net_path = synthetic(name)
    if net_path is None:
        net, genes = load_builtin_model(meta["idmode"])
    else:
        net = read_network(net_path)
        genes = net.nodes
    expr = read_expression(expr_path, samples=meta["samp"])
    return meta, landscape_points(net, genes, expr, samples=meta["samp"], build=meta["build"], compat_v1=compat)


def reference(name: str):
    """(node names, gene IDs, de-duplicated links by name, matched gene set) from the raw files."""
    meta, expr_path, net_path = synthetic(name)
    if net_path is None:
        nodes, _, edges = ref_medusa(shipped("netmod.ini"))
        genes = ref_codes_column(shipped("codes.ini"), CODES_COLUMN[meta["idmode"]])
    else:
        nodes, _, edges = ref_medusa(net_path)
        genes = nodes
    return nodes, genes, ref_dedup(edges), ref_expr_genes(expr_path)


def test_synthetic_cases_exist():
    assert len(CASES) >= 12, CASES


@pytest.mark.parametrize("name", CASES)
def test_compat_points_equal_frozen_oracle(name, equivalence):
    # pins the case.json rules (RULE-009/010/011/012/054/055/056/059)
    pts_text, _ = frozen(name)
    _, want = parse_points_dat(pts_text)
    meta, got = run_new(name, compat=True)
    assert_points_match(rows_of(got), want, label=f"{name} ({', '.join(meta['rules'])})")
    equivalence.record()


@pytest.mark.parametrize("name", CASES)
def test_rule068_not_found_equals_frozen_record_log(name, equivalence):
    _, rec = frozen(name)
    meta, got = run_new(name, compat=True)
    if rec is None:
        assert got.not_found == ()
    else:
        # every synthetic ID that can be missing is <= 20 characters, so v1.0's A20 cut is invisible
        assert list(got.not_found) == parse_record_ids(rec)
        assert record_heading(rec) == (f"{meta['idmode']}(s) not found:" if not meta["network"]
                                       else "Node(s) not found:")
    equivalence.record()


@pytest.mark.parametrize("name", CASES)
def test_q2i_default_equals_frozen_oracle_minus_unmatched(name, equivalence):
    pts_text, rec = frozen(name)
    _, want = parse_points_dat(pts_text)
    nodes, genes, links, matched = reference(name)
    meta, got = run_new(name, compat=False)
    expected = expected_default_from_oracle(want, nodes, genes, links, matched, meta["build"])
    if rec is None:
        assert expected == want      # every node matched: default == oracle
    assert_points_match(rows_of(got), expected, label=name)
    assert got.not_found == tuple(g for g in genes if g not in matched)
    equivalence.record()


@pytest.mark.parametrize("name", CASES)
def test_rule012_kind_layout(name):
    nodes, genes, links, matched = reference(name)
    meta, got = run_new(name, compat=True)
    b = meta["build"]
    want = ("node",) * (len(nodes) if b != "edge" else 0) + ("link",) * (len(links) if b != "node" else 0)
    assert got.kind == want
