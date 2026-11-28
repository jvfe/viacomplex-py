"""viacomplex.stats.analyze (default mode): ORD ranks, FDR columns and SIG flags.

Legacy source statsub.f90:408-539.
  RULE-007 kept : ORD = ascending rank of p, ties take the LARGEST rank (valid rows only).
                  descending rank = (G+1) - lowest ascending position of the tie group.
  RULE-008/Q2f  : BH step-up over the G valid rows. '*' for every row with ascending rank <= k*,
                  k* = max{k : p_(k) <= k*alpha/G}; '#' the same on p_low; else 'NS'.
                  2026-11-28: '#' uses the lower-tail p_low = (below+1)/(n_def+1), not 1 - p;
                  '*' wins if both apply. ORD and FDR columns stay on p (= p_up).
                  FDR low = alpha*rank_asc/G, FDR high = 1 - alpha*rank_desc/G.
  Q2a/Q2b       : NA rows (NaN observed) are excluded from G and get NaN ORD/FDR, SIG 'NA'.

p-values are made structural by design: a group holding the maximum ratio has p = 1/(n_def+1)
exactly (nothing can exceed it), and the others sit far (>15 SE) from every threshold.

2026-11-28: conditioned on defined draws. The 'ranks' fixture has a zero-total gene (Z1) in the
pool, so each group's n_def is its own Binomial(nboot, 5/6) count: gA/gB/gC get
p = 1/(n_def+1) with *different* n_def and no longer tie exactly. Expectations on that fixture
derive ORD/FDR from the actual p order (`_reference_ranks`). The RULE-007 tie rule is pinned on
`ranks_without_zero_gene`, where n_def = nboot for every group and the tie is exact.
"""

from __future__ import annotations

import math

import pytest

from .conftest import ranks_without_zero_gene, synthetic
from .helpers import make_inputs
from viacomplex.io import read_expression, read_gfags
from viacomplex.stats import analyze


def run(e, g, **kw):
    kw.setdefault("nboot", 5000)
    kw.setdefault("seed", 31337)
    return analyze(read_expression(e), read_gfags(g), **kw)


def by_name(res):
    return {r.name: r for r in res.rows}


A = pytest.approx


# ranks fixture (2026-11-28, conditioned on defined draws; 5 of the 6 pool genes are defined):
# gA..gC max ratio 0.75 -> p = 1/(n_def+1) each (own n_def, so not an exact tie);
# gD obs 0.5 -> p ~ 3/5; gE obs 0.25 (minimum) -> p ~ 4/5 and p_low = 1/(n_def+1);
# gF zero-total gene (NA); gG no gene matched (NA). G = 5 valid rows.
MAX_GROUPS = ("gA", "gB", "gC")
VALID = ("gA", "gB", "gC", "gD", "gE")


@pytest.fixture(scope="module")
def ranks():
    return by_name(run(*synthetic("ranks")))


@pytest.fixture(scope="module")
def ranks_exact(tmp_path_factory):
    # No zero-total gene in the pool: n_def = nboot, gA/gB/gC tie at exactly 1/(nboot+1).
    return by_name(run(*ranks_without_zero_gene(tmp_path_factory.mktemp("ranks_exact"))))


def _reference_ranks(rows, names, alpha):
    """RULE-007/008 from the actual p order: asc = largest tied rank, desc = G+1 - smallest
    tied rank; FDR low = alpha*asc/G, FDR high = 1 - alpha*desc/G."""
    ps = [rows[n].p_n for n in names]
    big_g = len(ps)
    out = {}
    for n in names:
        p = rows[n].p_n
        asc = sum(1 for v in ps if v <= p)
        desc = big_g - sum(1 for v in ps if v < p)
        out[n] = (asc, alpha * asc / big_g, 1 - alpha * desc / big_g)
    return out


class TestOrd:
    def test_rule007_ties_take_largest_rank(self, ranks_exact):
        # 2026-11-28: conditioned on defined draws. Exact 3-way tie needs n_def = nboot for all
        # three groups, i.e. a pool without zero-total genes (ranks_without_zero_gene).
        r = ranks_exact
        assert [r[g].n_def_n for g in VALID] == [5000] * 5
        assert [r[g].p_n for g in MAX_GROUPS] == [1 / 5001] * 3
        assert [r[g].ord_n for g in VALID] == [3, 3, 3, 4, 5]

    def test_rule007_ord_follows_actual_p_order_with_zero_total_gene_in_pool(self, ranks):
        # 2026-11-28: conditioned on defined draws. gA/gB/gC have p = 1/(n_def+1) with their own
        # n_def, so their ORD is their order among {1, 2, 3} (ties, if n_def happens to coincide,
        # take the largest rank, RULE-007). gD (p ~ 3/5) is 4th and gE (p ~ 4/5) 5th.
        ref = _reference_ranks(ranks, VALID, 0.05)
        assert [ranks[g].ord_n for g in VALID] == [ref[g][0] for g in VALID]
        assert max(ranks[g].ord_n for g in MAX_GROUPS) == 3
        assert (ranks["gD"].ord_n, ranks["gE"].ord_n) == (4, 5)

    def test_rule007_q2a_na_rows_have_no_rank_and_are_not_counted(self, ranks):
        assert math.isnan(ranks["gF"].ord_n) and math.isnan(ranks["gG"].ord_n)
        # every H is NA (m <= 1): no H ranks at all
        assert all(math.isnan(r.ord_h) for r in ranks.values())

    def test_rule007_two_way_tie_at_smallest_p_then_distinct_ranks(self, tmp_path):
        # Genes G1..G10 have ratio k/11; TOP (30,3) and TOP2 (60,6) share the maximum 10/11 with G10.
        # Two groups holding a max-ratio gene tie at p = 1/(n+1); t_mid (G5) p ~ 7/12; t_low (G1) ~ 11/12.
        genes = [f"p{k} G{k} {k} {11 - k}" for k in range(1, 11)]
        e, g = make_inputs(tmp_path, genes + ["q1 TOP 30 3", "q2 TOP2 60 6"],
                           ["t_mid G5", "t_top1 TOP", "t_top2 TOP2", "t_low G1"])
        res = by_name(run(e, g))
        # TOP/TOP2 ratio 10/11 is the maximum -> p = 1/(n+1) for both (tie, ranks 1-2 -> 2).
        # No zero-total gene in this pool, so n_def = nboot (2026-11-28 conditioning is a no-op).
        assert res["t_top1"].n_def_n == res["t_top2"].n_def_n == 5000
        assert res["t_top1"].p_n == res["t_top2"].p_n == 1 / 5001
        assert (res["t_top1"].ord_n, res["t_top2"].ord_n) == (2, 2)
        assert res["t_mid"].ord_n == 3          # p ~ 7/12
        assert res["t_low"].ord_n == 4          # p ~ 11/12


class TestFdrColumns:
    def test_rule008_fdr_low_is_alpha_rank_asc_over_g(self, ranks_exact):
        # Exact tie (no zero-total gene in the pool; 2026-11-28 conditioned on defined draws).
        assert [ranks_exact[g].fdr_n_low for g in VALID] == [
            A(0.03), A(0.03), A(0.03), A(0.04), A(0.05)]

    def test_rule008_fdr_high_is_one_minus_alpha_rank_desc_over_g(self, ranks_exact):
        # desc rank: tie group lowest asc position 1 -> 5; gD -> 2; gE -> 1.
        assert [ranks_exact[g].fdr_n_high for g in VALID] == [
            A(0.95), A(0.95), A(0.95), A(0.98), A(0.99)]

    def test_rule008_fdr_columns_follow_actual_p_order_with_zero_total_gene_in_pool(self, ranks):
        # 2026-11-28: conditioned on defined draws; ranks derived from the actual p order.
        ref = _reference_ranks(ranks, VALID, 0.05)
        assert [ranks[g].fdr_n_low for g in VALID] == [A(ref[g][1]) for g in VALID]
        assert [ranks[g].fdr_n_high for g in VALID] == [A(ref[g][2]) for g in VALID]
        assert (ranks["gD"].fdr_n_low, ranks["gD"].fdr_n_high) == (A(0.04), A(0.98))
        assert (ranks["gE"].fdr_n_low, ranks["gE"].fdr_n_high) == (A(0.05), A(0.99))

    def test_rule008_q2a_na_rows_have_nan_fdr(self, ranks):
        for g in ("gF", "gG"):
            assert math.isnan(ranks[g].fdr_n_low) and math.isnan(ranks[g].fdr_n_high)

    def test_rule038_rule008_fdrcut_scales_fdr_columns(self, tmp_path):
        # Exact tie: pool without zero-total gene (2026-11-28 conditioned on defined draws).
        res = by_name(run(*ranks_without_zero_gene(tmp_path), fdrcut=0.1))
        assert [res[g].fdr_n_low for g in ("gA", "gD", "gE")] == [A(0.06), A(0.08), A(0.1)]
        assert [res[g].fdr_n_high for g in ("gA", "gD", "gE")] == [A(0.9), A(0.96), A(0.98)]

    def test_rule038_rule008_fdrcut_one(self, tmp_path):
        res = by_name(run(*ranks_without_zero_gene(tmp_path), fdrcut=1.0))
        assert [res[g].fdr_n_low for g in ("gA", "gD", "gE")] == [A(0.6), A(0.8), A(1.0)]
        assert [res[g].fdr_n_high for g in ("gA", "gD", "gE")] == [A(0.0), A(0.6), A(0.8)]

    @pytest.mark.parametrize("fdrcut", [0.1, 1.0])
    def test_rule038_rule008_fdrcut_scales_fdr_columns_with_zero_total_gene_in_pool(self, fdrcut):
        # 2026-11-28: conditioned on defined draws; gD/gE ranks are structural (4, 5), gA..gC follow p.
        res = by_name(run(*synthetic("ranks"), fdrcut=fdrcut))
        ref = _reference_ranks(res, VALID, fdrcut)
        assert [res[g].fdr_n_low for g in VALID] == [A(ref[g][1]) for g in VALID]
        assert [res[g].fdr_n_high for g in VALID] == [A(ref[g][2]) for g in VALID]
        assert res["gE"].fdr_n_low == A(fdrcut) and res["gD"].fdr_n_low == A(0.8 * fdrcut)


class TestSigFlags:
    def test_rule008_q2f_star_for_tied_smallest_p(self, ranks_exact):
        # Exact tie at 1/(nboot+1) (no zero-total gene). gE holds the minimum ratio 0.25: nothing
        # can fall below it, so p_low = 1/(nboot+1) and BH on p_low flags it '#' (2026-11-28:
        # '#' from p_low; under the old 1 - p rule it was NS since 1 - p ~ 0.25).
        r = ranks_exact
        assert r["gE"].p_n_low == 1 / 5001
        assert [r[g].sig_n for g in VALID] == ["*", "*", "*", "NS", "#"]

    def test_rule008_q2f_star_for_smallest_p_and_hash_for_minimum_ratio(self, ranks):
        # 2026-11-28: conditioned on defined draws. gA..gC p = 1/(n_def+1) each -> '*'.
        # gD: p ~ 3/5, p_low ~ 1/5 -> NS. gE holds the minimum ratio 0.25 of the pool: nothing can
        # fall below it, so p_low = 1/(n_def+1) and BH on p_low flags it '#' (was NS when '#'
        # used 1 - p ~ 1/5).
        for g in MAX_GROUPS:
            assert ranks[g].p_n == 1 / (ranks[g].n_def_n + 1)
        assert ranks["gE"].p_n_low == 1 / (ranks["gE"].n_def_n + 1)
        assert [ranks[g].sig_n for g in VALID] == ["*", "*", "*", "NS", "#"]

    def test_rule008_q2a_na_rows_flag_na(self, ranks):
        # Legacy (oracle, fixture 'ranks'): gF/gG are '*' with p 0.0000 (false positives).
        assert (ranks["gF"].sig_n, ranks["gG"].sig_n) == ("NA", "NA")
        assert all(r.sig_h == "NA" for r in ranks.values())

    def test_rule038_fdrcut_zero_flags_nothing(self):
        # Every valid p is in (0, 1) here, so neither tail can satisfy p_(k) <= 0.
        res = by_name(run(*synthetic("ranks"), fdrcut=0.0))
        assert [res[g].sig_n for g in ("gA", "gB", "gC", "gD", "gE")] == ["NS"] * 5

    @staticmethod
    def _hundred_genes(tmp_path, groups):
        # gene Gi has ratio i/101 (i = 1..100), one probe each -> m=1 null P(bt > obs_i) = (100-i)/100
        lines = [f"p{i} G{i} {i} {101 - i}" for i in range(1, 101)]
        return make_inputs(tmp_path, lines, groups)

    def test_rule008_q2f_bh_step_up_flags_rank1_above_its_own_threshold(self, tmp_path):
        # RULE-008 spec: alpha .05, G 2, p ~ [0.03, 0.04]. Legacy per-rank thresholds [.025, .05]
        # give [NS, *]; BH step-up flags both (0.04 <= 2*.05/2).
        e, g = self._hundred_genes(tmp_path, ["X G97", "Y G96"])
        res = by_name(run(e, g, nboot=100000))
        assert res["X"].p_n == A(0.03, abs=0.004) and res["Y"].p_n == A(0.04, abs=0.004)
        assert (res["X"].ord_n, res["Y"].ord_n) == (1, 2)
        assert (res["X"].fdr_n_low, res["Y"].fdr_n_low) == (A(0.025), A(0.05))
        assert (res["X"].fdr_n_high, res["Y"].fdr_n_high) == (A(0.95), A(0.975))
        assert (res["X"].sig_n, res["Y"].sig_n) == ("*", "*")

    def test_rule008_q2f_hash_is_bh_on_p_low(self, tmp_path):
        # p ~ [0.97, 0.96]. 2026-11-28: '#' is BH on p_low = (below+1)/(n_def+1):
        # below G3 are G1, G2 -> p_low ~ 0.02; below G4 -> ~0.03. Both pass (k*.05/2) -> '#'.
        # Legacy: U NS (0.97 < 0.975), V '#'.
        e, g = self._hundred_genes(tmp_path, ["U G3", "V G4"])
        res = by_name(run(e, g, nboot=100000))
        assert res["U"].p_n == A(0.97, abs=0.004) and res["V"].p_n == A(0.96, abs=0.004)
        assert res["U"].p_n_low == A(0.02, abs=0.004) and res["V"].p_n_low == A(0.03, abs=0.004)
        assert (res["U"].ord_n, res["V"].ord_n) == (2, 1)
        assert (res["U"].sig_n, res["V"].sig_n) == ("#", "#")

    def test_rule008_q2f_hash_from_p_low_where_old_one_minus_p_rule_disagrees(self, tmp_path):
        # 2026-11-28: '#' from p_low conditioned on defined draws. Pool: H (3,1) 0.75, L (1,3) 0.25
        # and three zero-total genes Z1..Z3 (undefined N). m = 1, so 2 of 5 draws are defined.
        # gL (obs 0.25, the minimum): p_up = P(bt > .25 | def) ~ 1/2, p_low = 1/(n_def+1) -> '#'.
        # Old rule: p_old = (count+1)/(nboot+1) ~ 1/5 and 1 - p_old ~ 4/5 (undefined draws counted
        # as "not above") -> neither tail -> NS.  gH (max) -> '*' under both rules.
        e, g = make_inputs(tmp_path, ["p1 H 3 1", "p2 L 1 3", "p3 Z1 0 0", "p4 Z2 0 0", "p5 Z3 0 0"],
                           ["gH H", "gL L"])
        nb = 5000
        res = by_name(run(e, g, nboot=nb))
        gl = res["gL"]
        assert gl.p_n_low == 1 / (gl.n_def_n + 1)
        assert gl.p_n == A(0.5, abs=0.04)
        count_above = round(gl.p_n * (gl.n_def_n + 1)) - 1
        p_old = (count_above + 1) / (nb + 1)
        assert p_old == A(0.2, abs=0.03) and 1 - p_old > 0.05     # old rule: NS on both tails
        assert gl.sig_n == "#"
        assert res["gH"].p_n == 1 / (res["gH"].n_def_n + 1) and res["gH"].sig_n == "*"

    def test_rule008_q2f_star_wins_when_both_tails_pass(self, tmp_path):
        # 2026-11-28: '*' wins if both apply. One group alone in a pool of one gene: every draw
        # equals obs (a tie, counted in neither tail), so p_up = p_low = 1/(nboot+1); with G = 1
        # both pass BH at alpha .05 -> '*'.
        e, g = make_inputs(tmp_path, ["p1 G1 3 1"], ["A G1"])
        a = run(e, g, nboot=1000).rows[0]
        assert (a.p_n, a.p_n_low, a.n_def_n) == (1 / 1001, 1 / 1001, 1000)
        assert a.sig_n == "*"

    def test_rule008_q2f_tails_share_g_and_mid_p_is_ns(self, tmp_path):
        # 4 valid groups: p ~ .03, .04, .96, .97. Thresholds k*.05/4 = .0125,.025,.0375,.05:
        # no k satisfies either tail -> all NS (the tails are evaluated over the same G).
        e, g = self._hundred_genes(tmp_path, ["X G97", "Y G96", "U G3", "V G4"])
        res = by_name(run(e, g, nboot=100000))
        assert [res[k].sig_n for k in ("X", "Y", "U", "V")] == ["NS"] * 4

    def test_rule008_q2f_g_excludes_na_rows(self, tmp_path):
        # Same as the step-up case plus two NA groups: if NA rows were counted (G=4) the
        # thresholds would be .0125/.025 and nothing would flag. The zero-total gene Z is in the
        # pool: 2026-11-28 its draws are undefined and drop out of n_def (p ~ 3/100, not 3/101).
        lines = [f"p{i} G{i} {i} {101 - i}" for i in range(1, 101)] + ["pz Z 0 0"]
        e, g = make_inputs(tmp_path, lines, ["X G97", "Y G96", "NA1 Z", "NA2 MISSING"])
        res = by_name(run(e, g, nboot=100000))
        assert (res["X"].sig_n, res["Y"].sig_n) == ("*", "*")
        assert (res["NA1"].sig_n, res["NA2"].sig_n) == ("NA", "NA")
        assert (res["X"].fdr_n_low, res["Y"].fdr_n_low) == (A(0.025), A(0.05))
