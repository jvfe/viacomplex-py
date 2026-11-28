"""viacomplex.report.write_stat_csv: stat.csv layout (default mode).

Legacy source statsub.f90:542-590 (RULE-072 layout, RULE-073 not-found block). The legacy
file is ISO-8859-1 with LF line endings; the glossary contains byte 0xB4 ('GFAG\\xb4s').
Default-mode differences: NaN/NA cells print 'NA' right-aligned in the column width, and one
extra line 'Bootstrap seed:;<seed>' closes the summary block (Q2c).
"""

from __future__ import annotations

import pytest

from .conftest import frozen_runs, ranks_without_zero_gene, synthetic
from .helpers import (DASH56, DASH350, IDX, LEGACY_ENCODING, make_inputs, parse_stat, read_text,
                     without_seed_line)
from viacomplex.io import read_expression, read_gfags
from viacomplex.report import write_stat_csv
from viacomplex.stats import analyze

TITLE = "ViaComplex V.2.0: statistical analysis of GFAGs"   # v2 title (review M3, D-48); compat keeps v1.0's
GROUP_HDR = ("GFAG atributes;;;;GFAG activity;;GFAG diversity;;;GFAG comparison: activity;;;;;;;"
             "GFAG comparison: diversity")


def col_hdr(lo="0.050", hi="0.950"):
    return ("GFAG;GENES;M_Alpha; ;N_Alpha1;N_Alpha2;H_Alpha1;H_Alpha2; ;N_Alpha;P-Value;"
            f"FDR:{lo};FDR:{hi};ORD;SIG; ;H_Alpha;P-Value;FDR:{lo};FDR:{hi};ORD;SIG")


GLOSSARY = [
    "M_Alpha: Number of GFAG elements for bootstrapping",
    "N_Alpha1: GFAG\xb4s activity level in Array-1",
    "N_Alpha2: GFAG\xb4s activity level in Array-2",
    "H_Alpha1: GFAG\xb4s diversity in Array-1",
    "H_Alpha2: GFAG\xb4s diversity in Array-2",
    "N_Alpha: GFAG relative activity [N_Alpha1/ (N_Alpha1+ N_Alpha2)]",
    "H_Alpha: GFAG relative diversity [H_Alpha1/ (H_Alpha1+ H_Alpha2)]",
    "FDR: False Discovery Rate",
    "ORD: P-Value ordering",
    "SIG: *(significant increase), #(significant dencrease), NS(non-significant for the FDR)",
]
NF_BLOCK_HEAD = [
    " ", " ",
    " ----------------------------------------------------",
    " WARNING!!!",
    " There are genes not found in the arrays...",
    " It may bias the results.",
    " ----------------------------------------------------",
    "GFAG(s);Gene(s) not found",
]
NF_BLOCK_TAIL = " ----------------------------------------------------"
NA10 = "        NA"


def produce(tmp_path, e, g, *, nboot=1000, seed=4242, fdrcut=0.05, name="stat.csv", **kw):
    expr = read_expression(e)
    res = analyze(expr, read_gfags(g), nboot=nboot, seed=seed, fdrcut=fdrcut, **kw)
    out = tmp_path / name
    write_stat_csv(res, out, labels=expr.labels, fdrcut=fdrcut)
    return res, out


@pytest.fixture
def basic_csv(tmp_path):
    res, out = produce(tmp_path, *synthetic("basic"))
    return res, out, parse_stat(read_text(out))


class TestHeaderBlock:
    def test_rule072_title_labels_and_headers(self, basic_csv):
        _, _, p = basic_csv
        assert p.lines[:7] == [
            TITLE,
            "Array_1 (Exp.):;" + "ExpA".ljust(40),      # RULE-049 labels, A40
            "Array_2 (Contr.):;" + "CtrlB".ljust(40),
            DASH350, GROUP_HDR, DASH350, col_hdr(),
        ]

    @pytest.mark.parametrize("fdrcut,lo,hi", [(0.05, "0.050", "0.950"), (0.1, "0.100", "0.900"),
                                              (0.0, "0.000", "1.000"), (1.0, "1.000", "0.000"),
                                              (0.025, "0.025", "0.975")])
    def test_rule072_fdr_headers_are_f5_3_of_fdrcut_and_one_minus(self, tmp_path, fdrcut, lo, hi):
        _, out = produce(tmp_path, *synthetic("basic"), fdrcut=fdrcut)
        assert parse_stat(read_text(out)).lines[6] == col_hdr(lo, hi)


class TestRows:
    def test_rule072_row_order_and_22_cells(self, basic_csv):
        _, _, p = basic_csv
        assert p.names() == ["A", "B", "C", "D", "E"]
        assert all(len(r) == 22 for r in p.rows)

    def test_rule072_deterministic_cells_use_legacy_fixed_width_formats(self, basic_csv):
        # Identical to the oracle (fixtures/oracle/basic/run1.csv) for this non-NaN row.
        _, _, p = basic_csv
        a = p.row("A")
        assert ";".join(a[:10]) == ("A" + " " * 39 + ";       3.0;       2.0; ;    250.00;    150.00;"
                                    "    0.9710;    0.9183; ;    0.6250")
        assert a[IDX["sep3"]] == " " and a[IDX["H_Alpha"]] == "    0.5139"

    def test_rule072_structural_p_row_is_fully_deterministic(self, tmp_path):
        # ranks/gA: p = 1/5001 (F10.4 -> 0.0002), ORD 3 (F10.3), FDR .03/.95, SIG '*' (A3).
        # 2026-11-28 (conditioned on defined draws): the exact 3-way tie needs n_def = nboot, so the
        # zero-total gene Z1 is dropped from the pool (ranks_without_zero_gene).
        _, out = produce(tmp_path, *ranks_without_zero_gene(tmp_path / "in"), nboot=5000)
        gA = parse_stat(read_text(out)).row("gA")
        assert gA[:15] == ["gA".ljust(40), "       1.0", "       1.0", " ", "      3.00", "      1.00",
                           gA[6], gA[7], " ", "    0.7500", "    0.0002", "    0.0300", "    0.9500",
                           "     3.000", "*  "]

    def test_rule002_rule003_rule072_q2a_na_cells_print_na_right_aligned(self, tmp_path):
        _, out = produce(tmp_path, *synthetic("ranks"), nboot=1000)
        p = parse_stat(read_text(out))
        gF = p.row("gF")   # zero-total gene: N NA
        for col in ("N_Alpha", "P_N", "FDRlo_N", "FDRhi_N", "ORD_N"):
            assert gF[IDX[col]] == NA10, col
        assert gF[IDX["SIG_N"]].strip() == "NA" and len(gF[IDX["SIG_N"]]) == 3
        for name in p.names():   # every ranks group has m <= 1: H NA
            r = p.row(name)
            for col in ("H_Alpha", "P_H", "FDRlo_H", "FDRhi_H", "ORD_H"):
                assert r[IDX[col]] == NA10, (name, col)
            assert r[IDX["SIG_H"]].strip() == "NA"
        assert "NaN" not in read_text(out)

    def test_rule072_negative_zero_prints_without_sign(self, tmp_path):
        # zero_totals/OneEach: each array has a single non-zero gene -> H = -(1*ln 1)/ln 2 = -0.0.
        # oracle prints '    0.0000' (never '   -0.0000'); Python's '%10.4f' would print the sign.
        _, out = produce(tmp_path, *synthetic("zero_totals"))
        oe = parse_stat(read_text(out)).row("OneEach")
        assert (oe[IDX["H_Alpha1"]], oe[IDX["H_Alpha2"]]) == ("    0.0000", "    0.0000")

    def test_rule072_negative_value_formatting(self, tmp_path):
        # oracle (fixture 'negative'): H_Alpha1 '   -0.8774', H_Alpha '  -21.4786'.
        # 2026-11-28: default mode rejects negative signals, so negative numbers can only reach the
        # report in compat_v1 (v1.0 unchanged); the F10.4 formatting of negatives is pinned there.
        _, out = produce(tmp_path, *synthetic("negative"), compat_v1=True)
        a = parse_stat(read_text(out)).row("A")
        assert (a[IDX["H_Alpha1"]], a[IDX["H_Alpha2"]], a[IDX["H_Alpha"]]) == (
            "   -0.8774", "    0.9183", "  -21.4786")


class TestFooter:
    def test_rule072_summary_counts_i7_then_seed_line(self, basic_csv):
        res, _, p = basic_csv
        f = p.footer
        assert f[:3] == ["No. of probes in the GeneShips:;      8",
                         "No. of genes in all GFAGs:;      9",
                         "No. of matched gene/probe pairs:;      8"]
        seed_lines = [l for l in p.lines if l.startswith("Bootstrap seed:;")]
        assert seed_lines == [f"Bootstrap seed:;{res.seed}"] and res.seed == 4242
        i_seed, i_gloss = p.lines.index(seed_lines[0]), p.lines.index(GLOSSARY[0])
        assert p.lines.index(f[2]) < i_seed < i_gloss

    def test_rule072_glossary_text_and_separator(self, basic_csv):
        _, _, p = basic_csv
        rest = without_seed_line(p.footer)[3:]
        assert rest[0] == DASH56
        assert rest[1:11] == GLOSSARY

    def test_rule073_not_found_block(self, basic_csv):
        _, _, p = basic_csv
        rest = without_seed_line(p.footer)[3 + 1 + 10:]
        assert rest == NF_BLOCK_HEAD + ["A".ljust(40) + ";" + "FOO".ljust(40), NF_BLOCK_TAIL]

    def test_rule073_no_block_when_everything_matched(self, tmp_path):
        _, out = produce(tmp_path, *synthetic("zero_totals"))
        p = parse_stat(read_text(out))
        assert without_seed_line(p.footer)[3:] == [DASH56] + GLOSSARY
        assert "WARNING!!!" not in read_text(out)

    def test_rule073_rule053_unmatched_rows_listed_in_gfag_file_order_duplicate_once(self, tmp_path):
        # 2026-11-28 (RULE-053 reviewed: count once): the repeated 'B X' row is ignored, so it is
        # listed once, and the genes count is the 4 rows kept.
        e, g = make_inputs(tmp_path, ["p1 G1 3 1", "p2 G2 1 3"],
                           ["B X", "A G1", "A Y", "B X", "A G2"])
        res, out = produce(tmp_path, e, g)
        p = parse_stat(read_text(out))
        assert p.not_found() == [("B", "X"), ("A", "Y")]
        assert res.duplicates == [("B", "X")]
        assert p.footer[1:3] == ["No. of genes in all GFAGs:;      4",
                                 "No. of matched gene/probe pairs:;      2"]

    def test_rule073_rule053_compat_v1_unmatched_duplicate_listed_twice(self, tmp_path):
        # v1.0 (compat_v1, unchanged): one not-found entry per row, duplicates included.
        e, g = make_inputs(tmp_path, ["p1 G1 3 1", "p2 G2 1 3"],
                           ["B X", "A G1", "A Y", "B X", "A G2"])
        _, out = produce(tmp_path, e, g, compat_v1=True)
        p = parse_stat(read_text(out))
        assert p.not_found() == [("B", "X"), ("A", "Y"), ("B", "X")]
        assert p.footer[1] == "No. of genes in all GFAGs:;      5"


class TestFileProperties:
    def test_rule072_latin1_bytes_and_lf_endings(self, basic_csv):
        _, out, _ = basic_csv
        raw = out.read_bytes()
        assert b"\r" not in raw
        assert raw.endswith(b"\n")
        assert raw.count(b"GFAG\xb4s") == 4          # same bytes as the legacy file
        assert b"\xc2\xb4" not in raw                 # not UTF-8

    def test_rule067_existing_statfile_is_overwritten(self, tmp_path):
        (tmp_path / "stat.csv").write_text("old content that is much longer than nothing\n" * 500)
        _, out = produce(tmp_path, *synthetic("basic"))
        assert read_text(out).startswith(TITLE + "\n")
        assert "old content" not in read_text(out)

    def test_rule004_q2c_same_seed_gives_byte_identical_file(self, tmp_path):
        _, o1 = produce(tmp_path, *synthetic("basic"), seed=11, name="a.csv")
        _, o2 = produce(tmp_path, *synthetic("basic"), seed=11, name="b.csv")
        assert o1.read_bytes() == o2.read_bytes()

    def test_rule072_default_layout_equals_legacy_except_p_cells_and_seed(self, tmp_path, equivalence):
        # zero_totals has no unmatched gene; only ZeroA/OneEach H cells and p-derived cells differ.
        _, out = produce(tmp_path, *synthetic("zero_totals"), nboot=1000)
        new = parse_stat(read_text(out))
        old = parse_stat(frozen_runs("zero_totals")[0])
        # line 0 is the title: v2 names itself (D-48); everything else in the header block is v1.0's
        assert without_seed_line(new.lines[1:new.header_idx + 1]) == old.lines[1:old.header_idx + 1]
        assert without_seed_line(new.footer) == old.footer
        for name in ("ZeroA", "OneEach", "Norm"):
            # name, GENES, M, sep, N1, N2 (H1/H2 of NA-H groups are not pinned) ... N_Alpha, sep3
            n, o = new.row(name), old.row(name)
            assert n[:6] + n[8:10] + n[15:16] == o[:6] + o[8:10] + o[15:16], name
        assert new.row("Norm")[:10] == old.row("Norm")[:10]
        assert new.row("Norm")[16] == old.row("Norm")[16]     # H_Alpha '    0.4861'
        equivalence.record()


def test_rule072_labels_written_as_given(tmp_path):
    e, g = make_inputs(tmp_path, ["p1 G1 1 2"], ["A G1"], header="ID Gene MCF7_High MCF7_Control")
    _, out = produce(tmp_path, e, g)
    lines = read_text(out).split("\n")
    assert lines[1] == "Array_1 (Exp.):;MCF7_High" + " " * 31
    assert lines[2] == "Array_2 (Contr.):;MCF7_Control" + " " * 28
    assert LEGACY_ENCODING == "latin-1"


def test_hash_glossary_line_in_default_mode_only(tmp_path):
    # 2026-11-28: '#' comes from the lower-tail p, which has no column; the glossary says so
    _, out = produce(tmp_path, *synthetic("basic"), name="d.csv")
    assert any(l.startswith("SIG #: decided by the lower-tail") for l in read_text(out).split("\n"))
    _, out = produce(tmp_path, *synthetic("basic"), name="c.csv", compat_v1=True)
    assert not any(l.startswith("SIG #:") for l in read_text(out).split("\n"))


# ------------------------------------------------------------------ SEC-012 (2026-11-28): CSV injection
def test_sec012_formula_leading_names_are_prefixed_in_default_mode(tmp_path):
    e, g = make_inputs(tmp_path, ["p1 G1 3 1", "p2 G2 1 3", "p3 -G3 2 2"],
                       ["=HYPERLINK(1) G1", "=HYPERLINK(1) G2", "+plus G1", "@at G2", "Safe NOGENE",
                        "Safe -NO"], header="ID Gene =A +B")
    _, out = produce(tmp_path, e, g, name="d.csv")
    p = parse_stat(read_text(out))
    assert p.names() == ["'=HYPERLINK(1)", "'+plus", "'@at", "Safe"]
    assert p.lines[1] == "Array_1 (Exp.):;" + "'=A".ljust(40) and p.lines[2] == "Array_2 (Contr.):;" + "'+B".ljust(40)
    assert ("Safe", "'-NO") in p.not_found()
    assert not any(l.split(";")[0].startswith(("=", "+", "@")) for l in p.lines)


def test_sec012_compat_keeps_v1_bytes(tmp_path):
    e, g = make_inputs(tmp_path, ["p1 G1 3 1", "p2 G2 1 3"], ["=X G1", "=X G2"])
    _, out = produce(tmp_path, e, g, name="c.csv", compat_v1=True)
    assert parse_stat(read_text(out)).names() == ["=X"]


def test_v2_001_pipe_leading_cell_is_prefixed(tmp_path):
    e, g = make_inputs(tmp_path, ["p1 G1 3 1", "p2 G2 1 3"], ["|cmd G1", "|cmd G2"])
    _, out = produce(tmp_path, e, g, name="p.csv")
    assert parse_stat(read_text(out)).names() == ["'|cmd"]
