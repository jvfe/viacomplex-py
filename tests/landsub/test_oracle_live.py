"""Live dual execution against the instrumented v1.0 build, and legacy facts pinned live.

The `instr` fixture FAILS (never skips) when analysis/viacomplex/oracle/instrumented/bin/
viacomplex_instr is missing. Each run happens in a fresh temp dir (see instr_runner.py).

  A. frozen fixtures still equal a fresh oracle run
  B. compat_v1 equals fresh runs on the shipped data and on seeded random synthetic inputs
     (IDs <= 40 characters, because v1.0 truncates beyond that); default = oracle minus unmatched
  C. legacy facts, each next to the intended new behaviour where they differ
"""

from __future__ import annotations

import numpy as np
import pytest

from .conftest import synthetic, synthetic_cases, frozen, shipped
from .helpers import (assert_points_match, expected_default_from_oracle, expr_text, medusa_text,
                     parse_points_dat, parse_record_ids, record_heading, ref_dedup, rows_of, write)
from viacomplex.io import read_expression
from viacomplex.land import landscape_points, load_builtin_model
from viacomplex.network import NetworkFormatError, read_network

EXPR4 = expr_text([("p1", "A", 10, 20), ("p2", "B", 30, 40), ("p3", "C", 50, 60), ("p4", "D", 70, 80)])


def files(tmp_path, expr: str, net: str | None):
    e = write(tmp_path / "e.dat", expr)
    n = write(tmp_path / "n.dat", net) if net is not None else None
    return e, n


def last_message(run) -> str:
    """The console text printed by the `land` command (between the last two prompts)."""
    parts = run.console.split("ViaComplex > ")
    return parts[-2] if len(parts) >= 2 else run.console


def new_points(expr_path, net_path, *, samp, build="edgenode", compat=True, idmode="symbol"):
    if net_path is None:
        net, genes = load_builtin_model(idmode)
    else:
        net = read_network(net_path)
        genes = net.nodes
    return landscape_points(net, genes, read_expression(expr_path, samples=samp), samples=samp,
                            build=build, compat_v1=compat)


# ============================================================================ A. frozen fixtures
@pytest.mark.parametrize("name", synthetic_cases())
def test_frozen_fixture_still_equals_a_fresh_oracle_run(name, instr, equivalence):
    meta, expr, net = synthetic(name)
    run = instr(expr, net, samp=meta["samp"], build=meta["build"], idmode=meta["idmode"])
    pts_text, rec = frozen(name)
    assert run.points is not None, last_message(run)
    assert run.points_text == pts_text
    assert run.record == rec
    equivalence.record()


# ============================================================================ B. shipped data
SHIPPED_CASES = [
    # (expression, network, samp, build, idmode)   rules
    ("expression_a_b.dat", None, 2, "node", "symbol"),        # RULE-055/056/009
    ("expression_a_b.dat", None, 2, "edge", "symbol"),        # RULE-011/012
    ("expression_a_b.dat", None, 2, "edgenode", "symbol"),    # RULE-012
    ("expression_a.dat", None, 1, "edgenode", "symbol"),      # RULE-054/041
    ("expression_a_b.dat", None, 1, "edgenode", "symbol"),    # RULE-054: extra column ignored
    ("expression_a_b.dat", None, 2, "edgenode", "entrez"),    # RULE-009: no match, exp/ctr 0
    ("expression_a_b.dat", None, 2, "edgenode", "uniprot"),   # RULE-056: another codes column
    ("expression_a_b.dat", "stab_network.dat", 2, "edgenode", None),   # RULE-055 user Medusa
    ("expression_a_b.dat", "stab_network.dat", 1, "node", None),       # RULE-055/054
]


@pytest.mark.parametrize("expr,net,samp,build,idmode", SHIPPED_CASES)
def test_rule009_rule011_rule012_rule054_rule055_compat_equals_live_oracle_on_shipped_data(
        expr, net, samp, build, idmode, instr, equivalence):
    e = shipped(expr)
    n = shipped(net) if net else None
    run = instr(e, n, samp=samp, build=build, idmode=idmode or "symbol")
    assert run.points is not None, last_message(run)
    got = new_points(e, n, samp=samp, build=build, idmode=idmode or "symbol")
    assert_points_match(rows_of(got), run.points, label=f"{expr} {net} samp{samp} {build} {idmode}")
    if run.record is None:
        assert got.not_found == ()
    else:
        assert list(got.not_found) == parse_record_ids(run.record)
    equivalence.record()


def test_rule009_entrez_on_symbol_file_every_point_is_zero_live(instr, equivalence):
    run = instr(shipped("expression_a_b.dat"), samp=2, idmode="entrez")
    assert run.points and all(p[2:] == (0.0, 0.0) for p in run.points)
    assert len(parse_record_ids(run.record)) == 180
    got = new_points(shipped("expression_a_b.dat"), None, samp=2, idmode="entrez", compat=False)
    assert len(got.kind) == 0 and len(got.not_found) == 180     # Q2i: nothing to plot
    equivalence.record()


# ============================================================================ B. random synthetic
def random_inputs(tmp_path, seed: int):
    rng = np.random.default_rng(seed)
    n = int(rng.integers(4, 40))
    names = []
    for i in range(n):
        ln = int(rng.integers(1, 41))              # 1..40 characters: no v1.0 truncation
        stem = f"N{seed}x{i}_"
        names.append((stem + "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMN")[:max(ln, len(stem))][:40])
    assert len(set(names)) == n and max(map(len, names)) <= 40
    coords = np.round(rng.random((n, 2)), 4)
    edges = [(names[a], names[b]) for a, b in rng.integers(0, n, size=(int(rng.integers(2, 4 * n)), 2))]
    edges += edges[: int(rng.integers(0, 4))]                    # exact duplicates
    edges += [e[::-1] for e in edges[: int(rng.integers(0, 4))]]  # reversed duplicates
    rows = []
    for nm in names:
        if rng.random() < 0.75:
            for _ in range(int(rng.integers(1, 4))):
                rows.append((f"pr{len(rows)}", nm, *np.round(rng.uniform(0.5, 4000, 2), 3)))
    rows.append(("prX", "ZZZ", 1.0, 1.0))
    order = rng.permutation(len(rows))
    rows = [rows[i] for i in order]
    e = write(tmp_path / f"e{seed}.dat", expr_text(rows))
    net = write(tmp_path / f"n{seed}.dat", medusa_text(edges, [(nm, x, y) for nm, (x, y) in zip(names, coords)]))
    matched = {r[1] for r in rows}
    return e, net, names, ref_dedup(edges), matched


@pytest.mark.parametrize("seed,samp,build", [(1, 2, "edgenode"), (2, 2, "edge"), (3, 2, "node"),
                                             (4, 1, "edgenode"), (5, 1, "edge"), (6, 2, "edgenode"),
                                             (7, 1, "node"), (8, 2, "edgenode")])
def test_rule009_rule010_rule011_compat_and_default_on_random_inputs_live(tmp_path, seed, samp, build,
                                                                          instr, equivalence):
    e, n, names, links, matched = random_inputs(tmp_path, seed)
    run = instr(e, n, samp=samp, build=build)
    assert run.points is not None, last_message(run)
    compat = new_points(e, n, samp=samp, build=build, compat=True)
    assert_points_match(rows_of(compat), run.points, label=f"seed {seed} compat")
    default = new_points(e, n, samp=samp, build=build, compat=False)
    want = expected_default_from_oracle(run.points, names, names, links, matched, build)
    assert_points_match(rows_of(default), want, label=f"seed {seed} default")
    missing = [nm for nm in names if nm not in matched]
    assert list(default.not_found) == missing
    if missing:
        # v1.0 cuts IDs to 20 characters in the log (A20); compare on that prefix
        assert parse_record_ids(run.record) == [m[:20] for m in missing]
    else:
        assert run.record is None
    equivalence.record()


# ============================================================================ C. legacy facts
class TestLegacyNetworkFacts:
    @pytest.mark.parametrize("tag", ["*Vertices", "*vertices", "*VERTICES"])
    def test_rule057_v1_land_rejects_every_pajek_tag(self, tmp_path, tag, instr, equivalence):
        e, n = files(tmp_path, EXPR4, f'{tag} 2\n1 "A" 0.1 0.2\n2 "B" 0.3 0.4\n*Edges\n1 2\n')
        run = instr(e, n)
        assert "Inconsistent network format" in last_message(run)
        assert run.points is None and run.record is None
        # intended difference: the new reader accepts it
        lp = new_points(e, n, samp=2)
        assert rows_of(lp) == [pytest.approx(r) for r in
                               [(0.1, 0.2, 10, 20), (0.3, 0.4, 30, 40), (0.2, 0.3, 20, 30)]]
        equivalence.record()

    def test_rule057_v1_land_rejects_shipped_pajek_file(self, instr, equivalence):
        run = instr(shipped("expression_a_b.dat"), shipped("stab_network.net"), samp=2)
        assert "Inconsistent network format" in last_message(run)
        assert run.points is None and run.record is None
        equivalence.record()

    @pytest.mark.parametrize("tag", ["*edges", "*Edges", "*EDGES"])
    def test_rule057_v1_land_accepts_three_medusa_capitalisations(self, tmp_path, tag, instr, equivalence):
        e, n = files(tmp_path, EXPR4, medusa_text([("A", "B")], [("A", 0.1, 0.2), ("B", 0.3, 0.4)], head=tag))
        run = instr(e, n)
        assert run.points is not None
        assert_points_match(rows_of(new_points(e, n, samp=2)), run.points, label=tag)
        equivalence.record()

    def test_rule057_v1_land_rejects_mixed_case_medusa_tag_new_accepts(self, tmp_path, instr, equivalence):
        e, n = files(tmp_path, EXPR4, medusa_text([("A", "B")], [("A", 0.1, 0.2), ("B", 0.3, 0.4)], head="*eDGES"))
        run = instr(e, n)
        assert "Inconsistent network format" in last_message(run) and run.points is None
        assert len(new_points(e, n, samp=2).kind) == 3
        equivalence.record()

    def test_rule059_v1_missing_nodes_section_is_a_format_error(self, tmp_path, instr, equivalence):
        # v1.0 reads uninitialised variables here (linha, j: SEC-004), so its message varies by build
        # and run ("Error in network file format" on this one; the landtop suite saw others). Only
        # "an error, no points" is pinned. The new reader raises NetworkFormatError.
        e, n = files(tmp_path, EXPR4, "*edges\nA B\nB C\n")
        run = instr(e, n)
        assert "Error" in last_message(run)
        assert run.points is None and run.record is None
        with pytest.raises(NetworkFormatError):
            read_network(n)
        equivalence.record()

    def test_rule059_v1_capital_nodes_separator_is_a_format_error_new_accepts(self, tmp_path, instr, equivalence):
        e, n = files(tmp_path, EXPR4, "*edges\nA B\n*Nodes\nA 0 0\nB 1 1\n")
        run = instr(e, n)
        assert "Error" in last_message(run) and run.points is None   # message varies (SEC-004)
        assert read_network(n).nodes == ("A", "B")            # intended difference (Q5 tags)
        equivalence.record()

    @pytest.mark.parametrize("text", ["*edges\nA B\n*nodes\nA 0 0\n",        # 1 node
                                      "*edges\n*nodes\nA 0 0\nB 1 1\n"])     # 0 edges
    def test_rule059_v1_needs_one_edge_and_two_nodes(self, tmp_path, text, instr, equivalence):
        e, n = files(tmp_path, EXPR4, text)
        run = instr(e, n)
        assert "Error in network file format" in last_message(run)
        assert run.points is None and run.record is None
        with pytest.raises(NetworkFormatError):
            read_network(n)
        equivalence.record()

    def test_rule061_v1_reports_link_position_new_reports_file_line(self, tmp_path, instr, equivalence):
        e, n = files(tmp_path, EXPR4, "*edges\nA B\nB C\nA C\nC FOO\n*nodes\nA 0 0\nB 1 1\nC 2 2\n")
        run = instr(e, n)
        assert "Error in node-edge correpondence! ...edge line:     4 ?" in last_message(run)
        assert run.points is None and run.record is None      # RULE-066: nothing written
        with pytest.raises(NetworkFormatError) as ei:
            read_network(n)
        assert ei.value.line == 5
        equivalence.record()

    def test_rule061_v1_position_is_counted_after_dedup(self, tmp_path, instr, equivalence):
        e, n = files(tmp_path, EXPR4, "*edges\nA B\nB A\nA B\nB FOO\n*nodes\nA 0 0\nB 1 1\nC 2 2\n")
        run = instr(e, n)
        assert "Error in node-edge correpondence! ...edge line:     2 ?" in last_message(run)
        assert run.points is None
        with pytest.raises(NetworkFormatError) as ei:
            read_network(n)
        assert ei.value.line == 5
        equivalence.record()

    def test_rule061_v1_ignores_undeclared_node_in_a_self_loop_new_rejects(self, tmp_path, instr, equivalence):
        # v1.0 checks endpoints only after de-dup, which has already dropped the self-loop
        e, n = files(tmp_path, EXPR4, "*edges\nA B\nFOO FOO\n*nodes\nA 0 0\nB 1 1\n")
        run = instr(e, n)
        assert run.points == [pytest.approx(p) for p in [(0, 0, 10, 20), (1, 1, 30, 40), (0.5, 0.5, 20, 30)]]
        with pytest.raises(NetworkFormatError) as ei:
            read_network(n)
        assert ei.value.line == 3
        equivalence.record()

    def test_rule059_v1_bad_coordinate_reports_node_index_new_reports_file_line(self, tmp_path, instr, equivalence):
        e, n = files(tmp_path, EXPR4, "*edges\nA B\n*nodes\nA 0 0\nB x 1\n")
        run = instr(e, n)
        assert "Error reading nodes in network file! ...line:     2 ?" in last_message(run)
        assert run.points is None
        with pytest.raises(NetworkFormatError) as ei:
            read_network(n)
        assert ei.value.line == 5
        equivalence.record()

    def test_rule010_v1_dedup_contract_example(self, tmp_path, instr, equivalence):
        net = medusa_text([("A", "B"), ("C", "D"), ("B", "A"), ("A", "A"), ("C", "D")],
                          [("A", 0.1, 0.2), ("B", 0.3, 0.5), ("C", 0.7, 0.9), ("D", 0.2, 0.8)])
        e, n = files(tmp_path, EXPR4, net)
        run = instr(e, n, build="edge")
        # (B,A) midpoint (0.2, 0.35) signal (20, 30); (C,D) midpoint (0.45, 0.85) signal (60, 70)
        assert run.points == [pytest.approx(p, rel=1e-6) for p in
                              [(0.2, 0.35, 20.0, 30.0), (0.45, 0.85, 60.0, 70.0)]]
        assert_points_match(rows_of(new_points(e, n, samp=2, build="edge")), run.points)
        equivalence.record()

    def test_v1_duplicate_node_names_kept_and_links_use_the_last_new_rejects(self, tmp_path, instr, equivalence):
        e, n = files(tmp_path, EXPR4, "*edges\nA B\nB C\n*nodes\nA 0.1 0.2\nB 0.3 0.5\nC 0.7 0.9\nB 0.9 0.9\n")
        run = instr(e, n)
        assert run.points == [pytest.approx(p, rel=1e-6) for p in [
            (0.1, 0.2, 10, 20), (0.3, 0.5, 30, 40), (0.7, 0.9, 50, 60), (0.9, 0.9, 30, 40),
            (0.5, 0.55, 20, 30), (0.8, 0.9, 40, 50)]]          # links attach to the 2nd B (0.9, 0.9)
        with pytest.raises(NetworkFormatError):
            read_network(n)
        equivalence.record()

    def test_v1_medusa_quoted_names_are_unquoted(self, tmp_path, instr, equivalence):
        # list-directed input strips the quotes; the contract only specifies quotes for Pajek,
        # so only the legacy side is pinned here
        e, n = files(tmp_path, EXPR4, '*edges\n"A" B\n*nodes\n"A" 0.1 0.2\nB 0.3 0.4\n')
        run = instr(e, n)
        assert run.points == [pytest.approx(p, rel=1e-6) for p in
                              [(0.1, 0.2, 10, 20), (0.3, 0.4, 30, 40), (0.2, 0.3, 20, 30)]]
        assert run.record is None
        equivalence.record()


class TestLegacyMatchingFacts:
    def test_rule009_rule011_card_examples_live(self, tmp_path, instr, equivalence):
        e, n = files(tmp_path, expr_text([("p1", "RFC2", 50, 130), ("p2", "RFC2", 70, 110), ("p3", "XPC", 1, 2)]),
                     medusa_text([("RFC2", "XPC")], [("RFC2", 0.2, 0.4), ("XPC", 0.6, 0.8)]))
        run = instr(e, n)
        assert run.points == [pytest.approx(p, rel=1e-6) for p in
                              [(0.2, 0.4, 60, 120), (0.6, 0.8, 1, 2), (0.4, 0.6, 30.5, 61)]]
        for compat in (True, False):
            assert_points_match(rows_of(new_points(e, n, samp=2, compat=compat)), run.points)
        equivalence.record()

    def test_rule001_v1_truncates_ids_at_40_new_does_not(self, tmp_path, instr, equivalence):
        g40 = "G" * 40
        e, n = files(tmp_path, expr_text([("p1", g40 + "X", 10, 20), ("p2", g40 + "Y", 30, 40), ("p3", "B", 1, 2)]),
                     medusa_text([(g40 + "Z", "B")], [(g40 + "Z", 0.1, 0.2), ("B", 0.3, 0.4)]))
        run = instr(e, n)
        # v1.0: all three 41-char IDs are the same 40-char string -> node mean (20, 30), no log
        assert run.points == [pytest.approx(p, rel=1e-6) for p in
                              [(0.1, 0.2, 20, 30), (0.3, 0.4, 1, 2), (0.2, 0.3, 10.5, 16)]]
        assert run.record is None
        lp = new_points(e, n, samp=2, compat=True)
        assert lp.not_found == (g40 + "Z",)                    # intended difference (Q5)
        assert rows_of(lp)[0][2:] == (0.0, 0.0)
        equivalence.record()

    def test_rule054_v1_two_samples_on_three_columns_is_a_read_error_at_line_1(self, tmp_path, instr, equivalence):
        e, n = files(tmp_path, expr_text([("p1", "A", 10), ("p2", "B", 30)], header="ID Gene A"),
                     medusa_text([("A", "B")], [("A", 0, 0), ("B", 1, 1)]))
        run = instr(e, n, samp=2)
        assert 'Error reading "functional data" file! ...line:     1 ?' in last_message(run)
        assert run.points is None and run.record is None
        equivalence.record()

    def test_rule054_v1_one_sample_ignores_the_second_signal(self, tmp_path, instr, equivalence):
        e, n = files(tmp_path, expr_text([("p1", "A", 10, 999), ("p2", "B", 30, 999)]),
                     medusa_text([("A", "B")], [("A", 0, 0), ("B", 1, 1)]))
        run = instr(e, n, samp=1)
        assert run.points == [pytest.approx(p) for p in [(0, 0, 10, 1), (1, 1, 30, 1), (0.5, 0.5, 20, 1)]]
        assert_points_match(rows_of(new_points(e, n, samp=1)), run.points)
        equivalence.record()


class TestLegacyRecordLogFacts:
    def test_rule068_v1_log_only_when_nodes_missing(self, tmp_path, instr, equivalence):
        net = medusa_text([("A", "B"), ("B", "C")], [("A", 0, 0), ("B", 1, 1), ("C", 2, 2)])
        e, n = files(tmp_path, EXPR4, net)
        assert instr(e, n).record is None
        e2 = write(tmp_path / "e2.dat", expr_text([("p1", "A", 1, 2)]))
        assert instr(e2, n).record is not None
        equivalence.record()

    def test_rule068_v1_log_lists_ids_in_node_order_with_user_heading(self, tmp_path, instr, equivalence):
        nodes = [("Zeta", 0, 0), ("A", 1, 1), ("Mid", 2, 2), ("Beta", 3, 3)]
        e, n = files(tmp_path, expr_text([("p1", "A", 1, 2)]),
                     medusa_text([("Zeta", "A"), ("Mid", "Beta")], nodes))
        run = instr(e, n)
        assert parse_record_ids(run.record) == ["Zeta", "Mid", "Beta"]
        assert record_heading(run.record) == "Node(s) not found:"
        assert new_points(e, n, samp=2).not_found == ("Zeta", "Mid", "Beta")
        equivalence.record()

    def test_rule068_v1_log_wording_typos_and_landfile(self, tmp_path, instr, equivalence):
        e, n = files(tmp_path, expr_text([("p1", "A", 1, 2)]), medusa_text([("A", "B")], [("A", 0, 0), ("B", 1, 1)]))
        run = instr(e, n, landfile="mine.pdf")
        lines = [l.strip() for l in run.record.splitlines()]
        assert lines[0] == "ViaComplex v.1.0 (BETA)"
        assert "This is a record file" in lines
        assert "It gives node(s) nof found in the last data input (e.g. array file)" in lines
        assert lines[-1] == "Data analysis plottet at:mine.pdf"
        equivalence.record()

    def test_rule068_v1_builtin_heading_is_the_idmode(self, tmp_path, instr, equivalence):
        e = write(tmp_path / "e.dat", expr_text([("p1", "O95831", 1, 2)]))
        run = instr(e, samp=2, idmode="uniprot")
        assert record_heading(run.record) == "uniprot(s) not found:"
        ids = parse_record_ids(run.record)
        assert len(ids) == 179 and "O95831" not in ids
        assert list(new_points(e, None, samp=2, idmode="uniprot").not_found) == ids
        equivalence.record()

    def test_rule068_v1_cuts_ids_to_20_characters_new_keeps_them(self, tmp_path, instr, equivalence):
        long_id = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
        e, n = files(tmp_path, expr_text([("p1", "B", 1, 2)]),
                     medusa_text([(long_id, "B")], [(long_id, 0.1, 0.2), ("B", 0.3, 0.4)]))
        run = instr(e, n)
        assert parse_record_ids(run.record) == ["ABCDEFGHIJKLMNOPQRST"]
        assert new_points(e, n, samp=2).not_found == (long_id,)
        equivalence.record()
