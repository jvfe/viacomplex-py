"""compat_v1 (and default mode where it must agree) against the RECORDED instrumented baseline.

Baseline: analysis/viacomplex/oracle/baseline/land/<case>/{points.dat, file_rec.log, COMMAND.txt},
written by the instrumented v1.0 (record_baseline.py). Points compared within rel 1e-6, same count,
same order.
  RULE-011 links, RULE-012 build, RULE-041/054 samp, RULE-055 built-in vs user network,
  RULE-056 (Q2j) the ID join reproduces the positional join, RULE-009 node means,
  RULE-068 file_rec.log only when nodes are missing, same IDs in node order,
  RULE-057 Pajek rejected by v1.0 land (intended difference, see test_oracle_live).
"""

from __future__ import annotations

import re
from functools import lru_cache
from pathlib import Path

import pytest

from .conftest import BASELINE_DIR, require_file, shipped
from .helpers import (assert_points_match, parse_points_dat, parse_record_ids, read_text, record_heading,
                     rows_of)
from viacomplex.io import read_expression
from viacomplex.land import landscape_points, load_builtin_model
from viacomplex.network import read_network

# case -> (expression file, network file or None, samp, build, idmode)
CASES = {
    "land_gm_samp2_edgenode": ("expression_a_b.dat", None, 2, "edgenode", "symbol"),
    "land_gm_samp2_node": ("expression_a_b.dat", None, 2, "node", "symbol"),
    "land_gm_samp2_edge": ("expression_a_b.dat", None, 2, "edge", "symbol"),
    "land_gm_samp1_edgenode": ("expression_a.dat", None, 1, "edgenode", "symbol"),
    "land_gm_samp1_ab_file": ("expression_a_b.dat", None, 1, "edgenode", "symbol"),
    "land_gm_entrez_nomatch": ("expression_a_b.dat", None, 2, "edgenode", "entrez"),
    "land_medusa_samp2_edgenode": ("expression_a_b.dat", "stab_network.dat", 2, "edgenode", None),
}
EXPECTED_N = {"land_gm_samp2_edgenode": 1355, "land_gm_samp2_node": 180, "land_gm_samp2_edge": 1175,
              "land_gm_samp1_edgenode": 1355, "land_gm_samp1_ab_file": 1355,
              "land_gm_entrez_nomatch": 1355, "land_medusa_samp2_edgenode": 1355}


@lru_cache(maxsize=None)
def expression(name: str, samples: int):
    return read_expression(shipped(name), samples=samples)


def baseline(case: str):
    d = BASELINE_DIR / case
    command = read_text(require_file(d / "COMMAND.txt"))
    header, rows = parse_points_dat(read_text(require_file(d / "points.dat")))
    rec = d / "file_rec.log"
    return command, header, rows, (read_text(rec) if rec.is_file() else None)


def run_new(case: str, *, compat: bool):
    expr_name, net_name, samp, build, idmode = CASES[case]
    if net_name is None:
        net, genes = load_builtin_model(idmode)
    else:
        net = read_network(shipped(net_name))
        genes = net.nodes
    return landscape_points(net, genes, expression(expr_name, samp), samples=samp, build=build,
                            compat_v1=compat)


@pytest.mark.parametrize("case", list(CASES))
def test_baseline_command_is_the_case_we_think(case, baseline_dir):
    """Guards the CASES table: the recorded stdin sets the samp/build/idmode used here."""
    _, net_name, samp, build, idmode = CASES[case]
    command, header, rows, _ = baseline(case)
    assert f"set samp {samp}\n" in command and f"set build {build}\n" in command
    if idmode:
        assert f"set idmode {idmode}\n" in command
    assert re.search(r"^land expr\.dat" + (r" net\.dat$" if net_name else r"$"), command, re.M)
    assert len(rows) == EXPECTED_N[case] and header.endswith(f"build={build}")


@pytest.mark.parametrize("case", list(CASES))
def test_rule011_rule012_rule041_rule054_rule055_compat_points_equal_baseline(case, baseline_dir, equivalence):
    _, _, want, _ = baseline(case)
    got = run_new(case, compat=True)
    assert_points_match(rows_of(got), want, label=case)
    equivalence.record()


@pytest.mark.parametrize("case", list(CASES))
def test_rule012_kinds_follow_build(case, baseline_dir):
    build = CASES[case][3]
    got = run_new(case, compat=True)
    n_nodes = 180 if build != "edge" else 0
    n_links = 1175 if build != "node" else 0
    assert got.kind == ("node",) * n_nodes + ("link",) * n_links


@pytest.mark.parametrize("case", [c for c in CASES if CASES[c][4] != "entrez"])
def test_rule068_q2i_all_matched_cases_default_equals_baseline_and_no_log(case, baseline_dir, equivalence):
    _, _, want, rec = baseline(case)
    assert rec is None                      # v1.0 wrote no file_rec.log: every node matched
    got = run_new(case, compat=False)
    assert got.not_found == ()
    assert_points_match(rows_of(got), want, label=case)
    equivalence.record()


def test_rule009_rule068_entrez_nomatch_compat_zero_signals_and_log_ids(baseline_dir, equivalence):
    _, _, want, rec = baseline("land_gm_entrez_nomatch")
    got = run_new("land_gm_entrez_nomatch", compat=True)
    assert all(r[2:] == (0.0, 0.0) for r in want)          # legacy fact: every point is (0, 0)
    assert rec is not None and record_heading(rec) == "entrez(s) not found:"
    ids = parse_record_ids(rec)
    assert len(ids) == 180 and ids[0] == "9131"
    assert list(got.not_found) == ids                       # entrez IDs are < 20 chars: no v1.0 cut
    assert_points_match(rows_of(got), want, label="entrez compat")
    equivalence.record()


def test_q2i_entrez_nomatch_default_has_no_points_but_lists_every_node(baseline_dir, equivalence):
    _, _, _, rec = baseline("land_gm_entrez_nomatch")
    got = run_new("land_gm_entrez_nomatch", compat=False)
    assert len(got.kind) == 0
    assert list(got.not_found) == parse_record_ids(rec)
    equivalence.record()


def test_rule054_samp1_ab_file_equals_samp1_three_column_file(baseline_dir, equivalence):
    """v1.0 fact: one-sample mode reads column 3 only, so both baselines share exp; ctr is 1."""
    _, _, a, _ = baseline("land_gm_samp1_edgenode")
    _, _, ab, _ = baseline("land_gm_samp1_ab_file")
    assert all(r[3] == 1.0 for r in a + ab)
    # expression_a.dat's only signal column is MCF7_Control; expression_a_b.dat's first is MCF7_High
    got_ab = run_new("land_gm_samp1_ab_file", compat=True)
    assert_points_match(rows_of(got_ab), ab, label="samp1 ab")
    equivalence.record()


def test_rule011_link_points_in_baseline_are_endpoint_midpoints(baseline_dir, equivalence):
    """The recorded edgenode run satisfies RULE-011 on the netmod links (oracle self-check)."""
    _, _, rows, _ = baseline("land_gm_samp2_edgenode")
    net, _ = load_builtin_model("symbol")
    nodes, links = rows[:180], rows[180:]
    for (a, b), r in zip(net.links, links):
        want = tuple((nodes[a][k] + nodes[b][k]) / 2 for k in range(4))
        assert r == pytest.approx(want, rel=1e-6)
    equivalence.record()


def test_rule057_pajek_baseline_has_no_points(baseline_dir):
    d = BASELINE_DIR / "land_pajek_samp2"
    assert "Inconsistent network format" in read_text(require_file(d / "console.txt"))
    assert not (d / "points.dat").exists()
    assert not (d / "file_rec.log").exists()


def test_rule057_new_code_reads_the_pajek_baseline_input(baseline_dir):
    """Intended difference: the same input v1.0 rejected now yields 180 nodes + 1175 links."""
    net = read_network(shipped("stab_network.net"))
    got = landscape_points(net, net.nodes, expression("expression_a_b.dat", 2), samples=2)
    assert len(got.kind) == 1355 and got.not_found == ()


def test_rule057_pajek_node_signals_equal_the_medusa_baseline_by_name(baseline_dir, equivalence):
    """The Pajek copy of stab_network gives each node the signal v1.0 gave it in the Medusa run."""
    _, _, rows, _ = baseline("land_medusa_samp2_edgenode")
    medusa = read_network(shipped("stab_network.dat"))
    legacy = {name: r[2:] for name, r in zip(medusa.nodes, rows[:180])}
    pajek = read_network(shipped("stab_network.net"))
    got = landscape_points(pajek, pajek.nodes, expression("expression_a_b.dat", 2), samples=2, build="node")
    for name, r in zip(pajek.nodes, rows_of(got)):
        assert r[2:] == pytest.approx(legacy[name], rel=1e-6), name
    equivalence.record()
