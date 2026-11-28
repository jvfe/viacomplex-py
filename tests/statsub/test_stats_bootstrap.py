"""viacomplex.stats.analyze (default mode): bootstrap null, p-values and seeding.

Legacy source statsub.f90:327-406. Decided replacements (MODERNIZATION_BRIEF §7):
  Q2c/RULE-004  uniform with-replacement sampling, seeded; seed reported.
  Q2d/RULE-005  draw m GENES (per-gene probe means) from all distinct array genes.
  Q2e/RULE-006  p = (count(bt > obs) + 1) / (nboot + 1); NaN observed -> NA.
  Q2e amended 2026-11-28 (conditioned on defined draws): a draw whose statistic is undefined
                (NaN) is no evidence either way. With n_def = draws with a defined statistic:
                p_up = (count(bt > obs) + 1) / (n_def + 1)   (p_n / p_h, drives '*')
                p_low = (count(bt < obs) + 1) / (n_def + 1)  (p_n_low / p_h_low, drives '#')
                strict comparisons (ties in neither tail); n_def exposed as n_def_n / n_def_h;
                p NaN when obs is undefined or n_def < min(100, nboot) (stats.MIN_DEFINED).

Expected p-values come from exact enumeration of the null (helpers.exact_exceed_prob with
conditional=True: P(bt > obs | bt defined)), and are checked within 4 binomial standard errors
of the row's n_def. The same enumeration with legacy probe-row
weights reproduces the frozen oracle means (see test_compat_synthetic.py).
"""

from __future__ import annotations

import math

import pytest

from .conftest import synthetic
from .conftest import ranks_without_zero_gene
from .helpers import (assert_count_close, assert_p_close, exact_defined_prob, exact_exceed_prob,
                     make_inputs, stat_h, stat_n)
from viacomplex.io import read_expression, read_gfags
from viacomplex.stats import analyze

NB = 20000


def run(e, g, **kw):
    kw.setdefault("nboot", NB)
    kw.setdefault("seed", 2024)
    return analyze(read_expression(e), read_gfags(g), **kw)


def by_name(res):
    return {r.name: r for r in res.rows}


def _same(a, b):
    return (math.isnan(a) and math.isnan(b)) or a == b


# distinct array genes of fixtures/synthetic/basic (per-gene probe means), RULE-005/Q2d.
# G5 (0, 0) is a zero-total gene: N undefined alone, H undefined in any pair containing it.
BASIC_GENES = [(150, 50), (100, 100), (10, 30), (30, 10), (0, 0), (5, 5), (80, 20)]


def _on_grid(p, n_def):
    k = p * (n_def + 1)
    return abs(k - round(k)) < 1e-6


class TestPValueEstimator:
    def test_rule006_q2e_p_is_count_plus_one_over_n_def_plus_one(self):
        # 2026-11-28: conditioned on defined draws -> grid (count+1)/(n_def+1), not /(nboot+1).
        # basic has G5 (0,0) in the pool, so n_def < nboot for every group.
        res = run(*synthetic("basic"), nboot=1000)
        checked = 0
        for r in res.rows:
            for p, pl, nd in ((r.p_n, r.p_n_low, r.n_def_n), (r.p_h, r.p_h_low, r.n_def_h)):
                if math.isnan(p):
                    continue
                assert 100 <= nd < 1000, (r.name, nd)
                assert _on_grid(p, nd) and _on_grid(pl, nd), (r.name, p, pl, nd)
                assert 1 / (nd + 1) - 1e-15 <= p <= 1.0 and 1 / (nd + 1) - 1e-15 <= pl <= 1.0
                checked += 1
        assert checked == 7   # A, B, D, E for N; A, B, E for H

    def test_rule006_q2e_never_zero_when_nothing_exceeds_and_ties_do_not_count(self):
        # ranks: gA/gB/gC hold the maximum ratio 0.75; bootstrap draws equal to 0.75 are ties,
        # which do not count (strict >). count = 0 -> p = 1/(n_def+1) exactly. Legacy prints 0.0000.
        # 2026-11-28: conditioned on defined draws; Z1 (0,0) makes each group's n_def its own.
        res = by_name(run(*synthetic("ranks"), nboot=5000))
        for g in ("gA", "gB", "gC"):
            assert res[g].p_n == 1 / (res[g].n_def_n + 1)

    def test_rule006_q2e_max_ratio_p_is_one_over_nboot_plus_one_when_every_draw_is_defined(self, tmp_path):
        # 2026-11-28: with no zero-total gene in the pool n_def = nboot, so the v2.0 value
        # 1/(nboot+1) is unchanged.
        res = by_name(run(*ranks_without_zero_gene(tmp_path), nboot=5000))
        for g in ("gA", "gB", "gC"):
            assert (res[g].n_def_n, res[g].p_n) == (5000, 1 / 5001)

    def test_rule006_ties_count_in_neither_tail(self, tmp_path):
        # 2026-11-28: strict counts. Pool {G1, G2} both ratio 0.75: every draw ties obs, so
        # p_up = p_low = (0+1)/(n_def+1) with n_def = nboot.
        e, g = make_inputs(tmp_path, ["p1 G1 3 1", "p2 G2 6 2"], ["A G1"])
        a = run(e, g, nboot=2000).rows[0]
        assert (a.n_def_n, a.p_n, a.p_n_low) == (2000, 1 / 2001, 1 / 2001)

    def test_rule006_q2e_nan_observed_gives_nan_p(self):
        res = by_name(run(*synthetic("ranks"), nboot=1000))
        for g in ("gF", "gG"):      # zero-total gene / no matched gene
            assert math.isnan(res[g].p_n)
        for r in res.values():      # every ranks group has m <= 1 -> H NA
            assert math.isnan(r.p_h)


class TestLowerTailAndDefinedDraws:
    """2026-11-28: p_low, n_def and the MIN_DEFINED floor (conditioned on defined draws)."""

    @pytest.mark.parametrize("group,n_obs,h_obs", [
        ("A", 0.625, 0.5139353870425813),
        ("E", 230 / 300, 0.5192150635172784),
    ])
    def test_rule006_p_low_matches_conditional_exact_enumeration(self, group, n_obs, h_obs):
        # p_low = (count(bt < obs) + 1)/(n_def + 1) estimates P(bt < obs | bt defined).
        r = by_name(run(*synthetic("basic")))[group]
        assert _on_grid(r.p_n_low, r.n_def_n) and _on_grid(r.p_h_low, r.n_def_h)
        assert_p_close(r.p_n_low, exact_exceed_prob(BASIC_GENES, 2, n_obs, stat_n, eps=0.0,
                                                    conditional=True, tail="lower"),
                       r.n_def_n, label=f"{group} p_N_low")
        assert_p_close(r.p_h_low, exact_exceed_prob(BASIC_GENES, 2, h_obs, stat_h,
                                                    conditional=True, tail="lower"),
                       r.n_def_h, label=f"{group} p_H_low")

    def test_rule006_p_low_single_gene_exact_value(self, tmp_path):
        # Pool: H (3,1) .75, M (1,1) .5, L (1,3) .25, Z (0,0) undefined. Group {M}, obs 0.5.
        # Conditioned on the 3 defined genes: P(bt < .5 | def) = 1/3 (L), P(bt > .5 | def) = 1/3 (H);
        # draws of M itself tie and count in neither tail.
        e, g = make_inputs(tmp_path, ["p1 H 3 1", "p2 M 1 1", "p3 L 1 3", "p4 Z 0 0"], ["gM M"])
        m = run(e, g).rows[0]
        assert_count_close(m.n_def_n, NB, 3 / 4, label="n_def_n")
        assert_p_close(m.p_n_low, 1 / 3, m.n_def_n, label="p_N_low")
        assert_p_close(m.p_n, 1 / 3, m.n_def_n, label="p_N")
        assert m.p_n + m.p_n_low < 1   # the M ties are in neither count

    def test_rule006_n_def_values(self, tmp_path):
        # basic/A (m = 2): N undefined only for (G5, G5) -> P(def) = 48/49; H undefined for any
        # pair holding G5 (a zero total, or H1 = H2 = 0) -> P(def) = 36/49. basic/D (m = 1):
        # every H draw is undefined (m <= 1) -> n_def_h = 0, and N undefined only for G5 -> 6/7.
        res = by_name(run(*synthetic("basic")))
        a, d = res["A"], res["D"]
        assert exact_defined_prob(BASIC_GENES, 2, stat_n) == pytest.approx(48 / 49)
        assert exact_defined_prob(BASIC_GENES, 2, stat_h) == pytest.approx(36 / 49)
        assert_count_close(a.n_def_n, NB, 48 / 49, label="A n_def_n")
        assert_count_close(a.n_def_h, NB, 36 / 49, label="A n_def_h")
        assert_count_close(d.n_def_n, NB, 6 / 7, label="D n_def_n")
        assert d.n_def_h == 0 and math.isnan(d.p_h)
        # a pool without zero-total genes: every draw is defined
        e, g = make_inputs(tmp_path, ["p1 G1 3 1", "p2 G2 1 3", "p3 G3 2 2"], ["T G1", "T G2"])
        t = run(e, g, nboot=3000).rows[0]
        assert (t.n_def_n, t.n_def_h) == (3000, 3000)

    def test_rule006_na_when_fewer_than_min_defined_draws(self, tmp_path):
        # 2026-11-28: p NA when n_def < min(100, nboot). Pool: L, H and 98 zero-total genes -> about
        # 2% of m=1 draws are defined: n_def ~ 20 of 1000 < 100. obs N of {L} is defined (0.25).
        lines = ["p1 L 1 3", "p2 H 3 1"] + [f"z{i} Z{i} 0 0" for i in range(98)]
        e, g = make_inputs(tmp_path, lines, ["gL L"])
        r = run(e, g, nboot=1000).rows[0]
        assert r.n_alpha == 0.25
        assert 0 < r.n_def_n < 100
        assert math.isnan(r.p_n) and math.isnan(r.p_n_low) and r.sig_n == "NA"
        assert math.isnan(r.ord_n) and math.isnan(r.fdr_n_low)

    def test_rule006_min_defined_is_nboot_when_nboot_below_100(self, tmp_path):
        # min(100, nboot) with nboot = 50: every one of the 50 draws must be defined.
        # No zero-total gene: n_def = 50 -> p defined. With Z (0,0) as one of 3 pool genes,
        # P(all 50 defined) = (2/3)^50 ~ 1.6e-9 -> n_def < 50 -> p NA.
        e, g = make_inputs(tmp_path, ["p1 L 1 3", "p2 H 3 1"], ["gL L"])
        ok = run(e, g, nboot=50).rows[0]
        assert ok.n_def_n == 50 and not math.isnan(ok.p_n) and _on_grid(ok.p_n, 50)
        e, g = make_inputs(tmp_path, ["p1 L 1 3", "p2 H 3 1", "p3 Z 0 0"], ["gL L"])
        na = run(e, g, nboot=50).rows[0]
        assert na.n_def_n < 50 and math.isnan(na.p_n) and na.sig_n == "NA"


class TestNullSamplesGenesUniformly:
    def test_rule005_q2d_single_gene_null_is_gene_level(self):
        # basic/D: obs N = 0.5. 2026-11-28 conditioned on defined draws: G5 (0,0) is undefined, so
        # 6 defined genes; ratio > 0.5: G1 (0.75), G4 (0.75), G7 (0.8) -> 3/6.
        # (Probe-level sampling, conditioned, would give 4/7: p1 .667, p2 .8, p5 .75, p8 .8 of the
        # 7 defined probes.)
        d = by_name(run(*synthetic("basic")))["D"]
        assert_p_close(d.p_n, 3 / 6, d.n_def_n, label="basic/D p_N")

    def test_rule005_q2d_genes_with_many_probes_are_not_overweighted(self, tmp_path):
        # G1 has 3 probes (all 3:1), F has 1 probe (9:1, in no GFAG). Group {G1}: obs 0.75.
        # Gene-level: P(draw F) = 1/2. Probe-level would be 1/4.
        e, g = make_inputs(tmp_path, ["p1 G1 3 1", "p2 G1 6 2", "p3 G1 9 3", "p4 F 9 1"], ["A G1"])
        a = run(e, g).rows[0]
        assert_p_close(a.p_n, 0.5, NB, label="probe-weighting p_N")

    def test_rule005_q2d_draws_include_genes_in_no_gfag(self, tmp_path):
        # Only G1 is in a GFAG; X1..X3 (ratio 0.9) exist only in the array -> p = 3/4.
        e, g = make_inputs(tmp_path, ["p1 G1 3 1", "p2 X1 9 1", "p3 X2 18 2", "p4 X3 90 10"], ["A G1"])
        assert_p_close(run(e, g).rows[0].p_n, 0.75, NB, label="non-GFAG genes p_N")

    def test_rule004_q2c_uniform_over_genes_regardless_of_file_position(self, tmp_path):
        # Legacy nint(r*(N-1)+1) halves the first/last row weight. Uniform: 1/3 each.
        # Group {M} obs 0.5: only the FIRST gene R (0.75) exceeds -> 1/3 (legacy 0.25).
        # Group {L} obs 0.25: R and M exceed -> 2/3 (legacy 0.75).
        e, g = make_inputs(tmp_path, ["p1 R 3 1", "p2 M 1 1", "p3 L 1 3"], ["gM M", "gL L"])
        res = by_name(run(e, g))
        assert_p_close(res["gM"].p_n, 1 / 3, NB, label="gM")
        assert_p_close(res["gL"].p_n, 2 / 3, NB, label="gL")

    @pytest.mark.parametrize("group,m,n_obs,h_obs", [
        ("A", 2, 0.625, 0.5139353870425813),
        ("B", 2, 0.5, 0.5),
        ("E", 2, 230 / 300, 0.5192150635172784),
    ])
    def test_rule005_rule006_m2_null_matches_exact_enumeration(self, group, m, n_obs, h_obs):
        res = by_name(run(*synthetic("basic")))[group]
        # N sums are integer-exact, so ties are exact (eps=0); H near-ties are bracketed (eps 1e-9).
        # 2026-11-28: conditioned on defined draws -> P(bt > obs | bt defined), estimated over n_def.
        assert_p_close(res.p_n, exact_exceed_prob(BASIC_GENES, m, n_obs, stat_n, eps=0.0,
                                                  conditional=True), res.n_def_n,
                       label=f"{group} p_N")
        assert_p_close(res.p_h, exact_exceed_prob(BASIC_GENES, m, h_obs, stat_h, conditional=True),
                       res.n_def_h, label=f"{group} p_H")

    def test_rule005_m3_null_matches_exact_enumeration(self, tmp_path):
        genes = [(5, 1), (1, 5), (2, 3), (4, 4), (7, 2), (1, 1)]
        e, g = make_inputs(tmp_path, [f"p{i} G{i} {a} {b}" for i, (a, b) in enumerate(genes)],
                           ["T G0", "T G2", "T G3"])
        t = run(e, g).rows[0]
        obs = [genes[0], genes[2], genes[3]]
        assert t.m_alpha == 3
        # No zero in the pool: every draw is defined, so conditioning (2026-11-28) changes nothing.
        assert (t.n_def_n, t.n_def_h) == (NB, NB)
        assert_p_close(t.p_n, exact_exceed_prob(genes, 3, stat_n(obs), stat_n, eps=0.0,
                                                conditional=True), t.n_def_n, label="p_N")
        assert_p_close(t.p_h, exact_exceed_prob(genes, 3, stat_h(obs), stat_h, conditional=True),
                       t.n_def_h, label="p_H")


class TestSeeding:
    FIELDS = ["name", "genes", "m_alpha", "n_alpha1", "n_alpha2", "h_alpha1", "h_alpha2", "n_alpha",
              "h_alpha", "p_n", "p_h", "fdr_n_low", "fdr_n_high", "fdr_h_low", "fdr_h_high",
              "ord_n", "ord_h", "sig_n", "sig_h",
              "p_n_low", "p_h_low", "n_def_n", "n_def_h"]   # 2026-11-28 fields

    def _rows(self, res):
        return [[getattr(r, f) for f in self.FIELDS] for r in res.rows]

    def _assert_same(self, r1, r2):
        a, b = self._rows(r1), self._rows(r2)
        assert len(a) == len(b)
        for x, y in zip(a, b):
            assert all(_same(u, v) if isinstance(u, float) else u == v for u, v in zip(x, y)), (x, y)

    def test_rule004_q2c_same_seed_same_results(self):
        e, g = synthetic("basic")
        r1, r2 = run(e, g, nboot=2000, seed=7), run(e, g, nboot=2000, seed=7)
        assert r1.seed == r2.seed == 7
        self._assert_same(r1, r2)

    def test_rule004_q2c_unseeded_run_reports_a_seed_that_reproduces_it(self):
        e, g = synthetic("basic")
        r1 = analyze(read_expression(e), read_gfags(g), nboot=2000)
        assert isinstance(r1.seed, int)
        r2 = run(e, g, nboot=2000, seed=r1.seed)
        self._assert_same(r1, r2)

    def test_rule004_q2c_different_seeds_give_different_p_values(self):
        # basic/A p_N has true value ~0.51; two seeds giving identical p for all groups is negligible.
        e, g = synthetic("basic")
        p1 = [r.p_n for r in run(e, g, nboot=5000, seed=1).rows]
        p2 = [r.p_n for r in run(e, g, nboot=5000, seed=2).rows]
        assert any(not _same(a, b) for a, b in zip(p1, p2))

    def test_rule004_seed_does_not_change_deterministic_columns(self):
        e, g = synthetic("basic")
        a, b = run(e, g, nboot=1000, seed=1), run(e, g, nboot=1000, seed=99)
        for x, y in zip(a.rows, b.rows):
            for f in ["name", "genes", "m_alpha", "n_alpha1", "n_alpha2", "h_alpha1", "h_alpha2",
                      "n_alpha", "h_alpha"]:
                assert _same(getattr(x, f), getattr(y, f)) if isinstance(getattr(x, f), float) \
                    else getattr(x, f) == getattr(y, f)
