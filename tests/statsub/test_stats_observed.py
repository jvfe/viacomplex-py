"""viacomplex.stats.analyze (default mode): observed GFAG statistics.

Legacy source statsub.f90:200-325. Expected literals were derived by hand from the legacy
formulas and cross-checked against the 2009 oracle (fixtures/oracle/<name>/run1.csv shows
the same values to 4 decimals wherever Q2a/Q2b/Q2h/Q5 do not change the result).
"""

from __future__ import annotations

import math

import pytest

from .conftest import synthetic
from .helpers import make_inputs
from viacomplex.io import read_expression, read_gfags
from viacomplex.stats import analyze

NBOOT = 1000


def run(expr_path, gfag_path, **kw):
    kw.setdefault("nboot", NBOOT)
    kw.setdefault("seed", 12345)
    return analyze(read_expression(expr_path), read_gfags(gfag_path), **kw)


def by_name(result):
    return {r.name: r for r in result.rows}


def approx(x, rel=1e-12, abs=1e-12):
    return pytest.approx(x, rel=rel, abs=abs)


# ----------------------------------------------------------------------------- fixture 'basic'
@pytest.fixture(scope="module")
def basic():
    return run(*synthetic("basic"))


class TestBasicFixture:
    def test_rule052_groups_in_first_appearance_order(self, basic):
        assert [r.name for r in basic.rows] == ["A", "B", "C", "D", "E"]

    def test_rule001_rule002_spec_example_group_a(self, basic):
        # G1 two probes (100,50),(200,50) -> mean (150,50); G2 (100,100); FOO not found -> (0,0).
        a = by_name(basic)["A"]
        assert (a.genes, a.m_alpha) == (3, 2)
        assert a.n_alpha1 == approx(250.0) and a.n_alpha2 == approx(150.0)
        assert a.n_alpha == approx(0.625)

    def test_rule003_spec_example_group_a_diversity(self, basic):
        # shares (0.6,0.4) and (1/3,2/3), m=2 -> H1=0.97095, H2=0.91830, H=0.51394 (oracle: .9710/.9183/.5139)
        a = by_name(basic)["A"]
        assert a.h_alpha1 == approx(0.9709505944546688)
        assert a.h_alpha2 == approx(0.9182958340544894)
        assert a.h_alpha == approx(0.5139353870425813)

    def test_rule002_rule003_symmetric_group_b(self, basic):
        b = by_name(basic)["B"]
        assert (b.genes, b.m_alpha, b.n_alpha1, b.n_alpha2) == (2, 2, 40.0, 40.0)
        assert b.n_alpha == approx(0.5)
        assert b.h_alpha1 == approx(0.8112781244591328) and b.h_alpha2 == approx(0.8112781244591328)
        assert b.h_alpha == approx(0.5)

    def test_rule002_q2a_zero_total_group_is_na_not_star(self, basic):
        # Legacy (oracle): N_Alpha NaN, p 0.0000, SIG '*'. Q2a: N NaN, p NaN, sig 'NA'.
        c = by_name(basic)["C"]
        assert (c.genes, c.m_alpha, c.n_alpha1, c.n_alpha2) == (1, 1, 0.0, 0.0)
        assert math.isnan(c.n_alpha) and math.isnan(c.p_n) and c.sig_n == "NA"
        assert math.isnan(c.ord_n) and math.isnan(c.fdr_n_low) and math.isnan(c.fdr_n_high)

    def test_rule003_q2b_single_gene_group_h_is_na_but_n_is_valid(self, basic):
        # Legacy (oracle): H NaN -> p_H 0.0000, SIG '*'. Q2b: H NaN, p NaN, sig 'NA'.
        d = by_name(basic)["D"]
        assert (d.genes, d.m_alpha, d.n_alpha1, d.n_alpha2) == (1, 1, 5.0, 5.0)
        assert d.n_alpha == approx(0.5) and not math.isnan(d.p_n) and d.sig_n in ("*", "#", "NS")
        assert math.isnan(d.h_alpha) and math.isnan(d.p_h) and d.sig_h == "NA"
        assert math.isnan(d.ord_h) and math.isnan(d.fdr_h_low) and math.isnan(d.fdr_h_high)

    def test_rule001_same_gene_in_two_groups_is_matched_for_each(self, basic):
        # G1 is in A and E; E = G7 (80,20) + G1 (150,50).
        e = by_name(basic)["E"]
        assert (e.genes, e.m_alpha, e.n_alpha1, e.n_alpha2) == (2, 2, 230.0, 70.0)
        assert e.n_alpha == approx(230 / 300)
        assert e.h_alpha1 == approx(0.9321115676166747)
        assert e.h_alpha2 == approx(0.8631205685666311)
        assert e.h_alpha == approx(0.5192150635172784)

    def test_rule072_rule073_counts_and_not_found(self, basic):
        assert basic.n_probes == 8
        assert basic.n_gfag_rows == 9
        assert basic.n_matched == 8   # counts matched GFAG rows, not probes (RULE-072 note)
        assert basic.not_found == [("A", "FOO")]


# ----------------------------------------------------------------------------- RULE-001 details
class TestGeneMatching:
    def test_rule001_match_is_case_sensitive(self, tmp_path):
        e, g = make_inputs(tmp_path, ["p1 DDR1 100 50", "p2 G2 10 10"], ["A ddr1", "A G2", "A DDR1"])
        r = run(e, g)
        a = r.rows[0]
        assert (a.genes, a.m_alpha, a.n_alpha1, a.n_alpha2) == (3, 2, 110.0, 60.0)
        assert r.not_found == [("A", "ddr1")]
        assert r.n_matched == 2

    def test_rule001_match_uses_gene_column_not_probe_column(self, tmp_path):
        e, g = make_inputs(tmp_path, ["G1 X1 100 50", "p2 G1 7 3"], ["A G1"])
        a = run(e, g).rows[0]
        assert (a.n_alpha1, a.n_alpha2) == (7.0, 3.0)

    def test_rule001_per_gene_mean_over_all_probes(self, tmp_path):
        e, g = make_inputs(tmp_path, ["p1 G1 1 10", "p2 G1 2 20", "p3 G1 6 30", "p4 G2 1 1"], ["A G1"])
        a = run(e, g).rows[0]
        assert (a.m_alpha, a.n_alpha1, a.n_alpha2) == (1, 3.0, 20.0)

    def test_rule001_q5_ids_differing_after_char_40_do_not_collide(self):
        # compat/legacy (oracle, fixture 'groups'): '..._one' matches both p4 and p5 -> mean (4,6).
        # Default (Q5): exact full-length match -> only p4 (7,3).
        res = run(*synthetic("groups"))
        long_ = by_name(res)["Long"]
        assert (long_.genes, long_.m_alpha) == (2, 2)
        assert long_.n_alpha1 == approx(37.0) and long_.n_alpha2 == approx(13.0)
        assert long_.n_alpha == approx(0.74)
        assert long_.h_alpha1 == approx(0.6997722217733069)
        assert long_.h_alpha2 == approx(0.7793498372920851)
        assert long_.h_alpha == approx(0.47309971309296117)

    def test_rule001_unmatched_gene_counts_in_genes_but_not_m(self, tmp_path):
        e, g = make_inputs(tmp_path, ["p1 G1 3 1", "p2 G2 1 3"], ["A G1", "A NOPE1", "A G2", "A NOPE2"])
        r = run(e, g)
        a = r.rows[0]
        assert (a.genes, a.m_alpha, a.n_alpha1, a.n_alpha2) == (4, 2, 4.0, 4.0)
        assert r.not_found == [("A", "NOPE1"), ("A", "NOPE2")]
        assert (r.n_gfag_rows, r.n_matched) == (4, 2)

    def test_rule073_not_found_lists_one_entry_per_group_row_in_file_order(self, tmp_path):
        e, g = make_inputs(tmp_path, ["p1 G1 3 1"], ["B X", "A G1", "A X", "B Y"])
        r = run(e, g)
        assert r.not_found == [("B", "X"), ("A", "X"), ("B", "Y")]
        assert r.n_matched == 1


# ----------------------------------------------------------------------------- RULE-052/053
class TestGroups:
    def test_rule052_q2h_group_names_case_insensitive_first_occurrence_displayed(self):
        # Legacy (oracle): 'Apop', 'apop', 'APOP' are 3 GFAGs. Q2h: one group named 'Apop'.
        res = run(*synthetic("groups"))
        assert [r.name for r in res.rows] == [
            "Apop", "Long",
            "VeryLongGroupNameThatExceedsFortyCharacters_X",
            "VeryLongGroupNameThatExceedsFortyCharacters_Y",
        ]

    def test_rule052_rule053_merged_group_counts_duplicate_row_once(self):
        # Apop rows: G1, G2 (as 'apop'), G3 (as 'APOP'), G1 again (duplicate).
        # 2026-11-28 (RULE-053 reviewed "duplicates should be counted once"): the repeated
        # 'Apop G1' row is ignored. G1 (100,50) + G2 (30,10) + G3 (10,30): N1 140, N2 90.
        # H from the legacy formula: shares (100,30,10)/140 and (50,10,30)/90, ln 3.
        res = run(*synthetic("groups"))
        apop = by_name(res)["Apop"]
        assert (apop.genes, apop.m_alpha) == (3, 3)
        assert apop.n_alpha1 == approx(140.0) and apop.n_alpha2 == approx(90.0)
        assert apop.n_alpha == approx(140 / 230)
        assert apop.h_alpha1 == approx(0.6908140210976048)
        assert apop.h_alpha2 == approx(0.8527924884900403)
        assert apop.h_alpha == approx(0.4475324616777802)
        assert res.duplicates == [("Apop", "G1")]
        assert (res.n_gfag_rows, res.n_matched) == (7, 7)

    def test_rule052_rule053_compat_v1_merged_group_keeps_duplicate_row(self):
        # v1.0 (compat_v1) counted the duplicate twice and kept groups case-sensitive (RULE-052):
        # 'Apop' holds G1 twice -> N1 200, N2 100, and nothing is reported as a duplicate.
        res = run(*synthetic("groups"), compat_v1=True)
        apop = by_name(res)["Apop"]
        assert (apop.genes, apop.m_alpha, apop.n_alpha1, apop.n_alpha2) == (2, 2, 200.0, 100.0)
        assert res.duplicates == []

    def test_rule052_q2h_long_group_names_are_not_truncated(self):
        # Legacy (oracle) merges the two 45-char names into one 40-char GFAG.
        res = by_name(run(*synthetic("groups")))
        x = res["VeryLongGroupNameThatExceedsFortyCharacters_X"]
        y = res["VeryLongGroupNameThatExceedsFortyCharacters_Y"]
        assert (x.genes, x.n_alpha1, x.n_alpha2) == (1, 100.0, 50.0)
        assert (y.genes, y.n_alpha1, y.n_alpha2) == (1, 30.0, 10.0)

    def test_rule052_unsorted_group_rows_accumulate_into_first_appearance_order(self, tmp_path):
        e, g = make_inputs(tmp_path, ["p1 G1 1 1", "p2 G2 2 1", "p3 G3 1 2"],
                           ["Zeta G1", "alpha G2", "ZETA G3", "Alpha G1"])
        res = run(e, g)
        assert [r.name for r in res.rows] == ["Zeta", "alpha"]
        z, a = res.rows
        assert (z.genes, z.n_alpha1, z.n_alpha2) == (2, 2.0, 3.0)
        assert (a.genes, a.n_alpha1, a.n_alpha2) == (2, 3.0, 2.0)

    def test_rule053_duplicate_rows_count_once(self, tmp_path):
        # 2026-11-28 (RULE-053 reviewed: count once): the second 'A TP53' is ignored.
        e, g = make_inputs(tmp_path, ["p1 TP53 10 5", "p2 G2 1 1"], ["A TP53", "A G2", "A TP53"])
        r = run(e, g)
        a = r.rows[0]
        assert (a.genes, a.m_alpha, a.n_alpha1, a.n_alpha2) == (2, 2, 11.0, 6.0)
        assert (r.n_gfag_rows, r.n_matched) == (2, 2)     # rows kept
        assert r.duplicates == [("A", "TP53")]

    def test_rule053_compat_v1_duplicate_rows_double_count(self, tmp_path):
        # v1.0 behaviour, unchanged in compat_v1: a repeated row adds its gene again.
        e, g = make_inputs(tmp_path, ["p1 TP53 10 5", "p2 G2 1 1"], ["A TP53", "A G2", "A TP53"])
        r = run(e, g, compat_v1=True)
        a = r.rows[0]
        assert (a.genes, a.m_alpha, a.n_alpha1, a.n_alpha2) == (3, 3, 21.0, 11.0)
        assert (r.n_gfag_rows, r.n_matched) == (3, 3)
        assert r.duplicates == []

    def test_rule053_rule073_duplicate_unmatched_row_listed_once(self, tmp_path):
        # 2026-11-28 (RULE-053 count once): the repeated unmatched row is dropped before matching,
        # so the not-found list (RULE-073) no longer repeats it.
        e, g = make_inputs(tmp_path, ["p1 G1 1 1"], ["A G1", "A NO", "A NO"])
        r = run(e, g)
        assert r.not_found == [("A", "NO")]
        assert r.duplicates == [("A", "NO")]
        assert (r.rows[0].genes, r.rows[0].m_alpha, r.n_gfag_rows, r.n_matched) == (2, 1, 2, 1)

    def test_rule053_q2h_duplicate_key_is_case_insensitive_group_exact_gene(self, tmp_path):
        # 2026-11-28 (RULE-053 count once): the key is (casefolded group, exact gene).
        # 'APOP G1' repeats 'Apop G1' (Q2h) and is reported as written; 'Apop g1' is another gene
        # (gene IDs are case-sensitive, RULE-001); 'B G1' is another group.
        e, g = make_inputs(tmp_path, ["p1 G1 3 1", "p2 g1 1 3"],
                           ["Apop G1", "APOP G1", "Apop g1", "B G1", "apop G1"])
        r = run(e, g)
        assert r.duplicates == [("APOP", "G1"), ("apop", "G1")]
        apop = by_name(r)["Apop"]
        assert (apop.genes, apop.m_alpha, apop.n_alpha1, apop.n_alpha2) == (2, 2, 4.0, 4.0)
        assert by_name(r)["B"].genes == 1
        assert (r.n_gfag_rows, r.n_matched) == (3, 3)

    def test_rule053_duplicates_listed_in_file_order(self, tmp_path):
        # 2026-11-28 (RULE-053 count once): every repeat is listed, in GFAG file order, including
        # a third occurrence and unmatched genes.
        e, g = make_inputs(tmp_path, ["p1 G1 1 1", "p2 G2 1 2"],
                           ["B G2", "A G1", "A X", "B G2", "A G1", "A X", "B G2"])
        r = run(e, g)
        assert r.duplicates == [("B", "G2"), ("A", "G1"), ("A", "X"), ("B", "G2")]
        assert (r.n_gfag_rows, r.n_matched) == (3, 2)
        assert r.not_found == [("A", "X")]

    def test_rule053_no_duplicates_gives_empty_list(self, tmp_path):
        e, g = make_inputs(tmp_path, ["p1 G1 1 1"], ["A G1", "B G1"])
        assert run(e, g).duplicates == []


# ----------------------------------------------------------------------------- RULE-002/003 edges
class TestNaEdges:
    def test_rule002_q2a_group_with_no_matched_gene_is_na(self, tmp_path):
        e, g = make_inputs(tmp_path, ["p1 G1 1 2", "p2 G2 3 4"], ["A G1", "A G2", "Empty MISSING"])
        empty = by_name(run(e, g))["Empty"]
        assert (empty.genes, empty.m_alpha, empty.n_alpha1, empty.n_alpha2) == (1, 0, 0.0, 0.0)
        assert math.isnan(empty.n_alpha) and math.isnan(empty.h_alpha)
        assert math.isnan(empty.p_n) and math.isnan(empty.p_h)
        assert (empty.sig_n, empty.sig_h) == ("NA", "NA")

    def test_rule002_one_array_zero_total_gives_valid_n_of_zero(self):
        # zero_totals/ZeroA: (0,5),(0,3) -> N1=0, N2=8, N_alpha=0.0 (oracle 0.0000) - total is not 0.
        za = by_name(run(*synthetic("zero_totals")))["ZeroA"]
        assert (za.genes, za.m_alpha, za.n_alpha1, za.n_alpha2) == (2, 2, 0.0, 8.0)
        assert za.n_alpha == 0.0 and not math.isnan(za.p_n)

    def test_rule003_q2b_one_array_zero_total_makes_h_na(self):
        # Legacy (oracle): H_Alpha 0.0000 (a valid-looking value). Q2b: a zero total -> H NA.
        za = by_name(run(*synthetic("zero_totals")))["ZeroA"]
        assert math.isnan(za.h_alpha) and math.isnan(za.p_h) and za.sig_h == "NA"

    def test_rule003_q2b_h1_plus_h2_zero_is_na(self):
        # OneEach: (4,0),(0,6): each array has one non-zero gene -> H1=H2=0 -> 0/0.
        oe = by_name(run(*synthetic("zero_totals")))["OneEach"]
        assert oe.n_alpha == approx(0.4) and not math.isnan(oe.p_n)
        assert oe.h_alpha1 == 0.0 and oe.h_alpha2 == 0.0
        assert math.isnan(oe.h_alpha) and math.isnan(oe.p_h) and oe.sig_h == "NA"

    def test_rule002_rule003_regular_group_next_to_na_groups(self):
        norm = by_name(run(*synthetic("zero_totals")))["Norm"]
        assert norm.n_alpha == approx(0.375)
        assert norm.h_alpha1 == approx(0.9182958340544894)
        assert norm.h_alpha2 == approx(0.9709505944546688)
        assert norm.h_alpha == approx(0.4860646129574186)

    def test_rule002_rule003_negative_signals_use_legacy_formula_unchanged(self):
        # oracle (fixture 'negative'): H1 -0.8774, H 0.9183, H_Alpha -21.4786, N 0.2500.
        # Negative input is not guarded in v1.0 (SEC-013). 2026-11-28: default mode now rejects
        # negative signals (see test_rule002_rule003_negative_signal_rejected_in_default_mode), so
        # the legacy formula on negative input is pinned in compat_v1, where v1.0 is unchanged.
        a = run(*synthetic("negative"), compat_v1=True).rows[0]
        assert (a.n_alpha1, a.n_alpha2) == (2.0, 6.0)
        assert a.n_alpha == approx(0.25)
        assert a.h_alpha1 == approx(-0.8774437510817343)
        assert a.h_alpha2 == approx(0.9182958340544894)
        assert a.h_alpha == approx(-21.478555981268208)

    def test_rule002_rule003_negative_signal_rejected_in_default_mode(self):
        # 2026-11-28: negative signals are rejected in default mode (shares of N/H are meaningless).
        e, g = synthetic("negative")
        with pytest.raises(ValueError, match="non-negative"):
            analyze(read_expression(e), read_gfags(g), nboot=NBOOT, seed=1)

    def test_rule002_rule003_single_negative_value_anywhere_is_rejected(self, tmp_path):
        # 2026-11-28: one negative value in the second array of a gene in no GFAG still fails.
        e, g = make_inputs(tmp_path, ["p1 G1 1 2", "p2 G2 3 4", "p3 X 5 -0.001"], ["A G1", "A G2"])
        with pytest.raises(ValueError):
            run(e, g)

    def test_rule002_rule003_zero_signals_are_allowed_in_default_mode(self, tmp_path):
        # 2026-11-28: zeros are allowed (only < 0 is rejected).
        e, g = make_inputs(tmp_path, ["p1 G1 0 2", "p2 G2 3 0", "p3 G3 0 0"], ["A G1", "A G2"])
        a = run(e, g).rows[0]
        assert (a.n_alpha1, a.n_alpha2) == (3.0, 2.0) and a.n_alpha == approx(0.6)
