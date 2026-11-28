"""compat_v1 (Q4) vs the FROZEN oracle outputs for the synthetic fixtures.

Frozen with fixtures/freeze_oracle.py (5 legacy runs each, idmode symbol, nboot 5000,
fdrcut 0.05; exact stdin in fixtures/oracle/<name>/COMMAND.txt). Missing fixtures FAIL.

Deterministic cells and every non-row line are compared byte-exact; p-values within 4 binomial
SE of the 5-run oracle mean (legacy p = count/nboot). Where p is structural (NaN observed -> 0,
or nothing can exceed the observed value -> 0) the whole row is compared byte-exact.
"""

from __future__ import annotations

import math

import pytest

from .conftest import FROZEN_NBOOT, frozen_runs, synthetic
from .helpers import (IDX, P_DEPENDENT, assert_p_close, exact_exceed_prob, fnum, masked,
                     nint_row_weights, parse_stat, read_text, stat_n)
from viacomplex.io import read_expression, read_gfags
from viacomplex.report import write_stat_csv
from viacomplex.stats import analyze

CASES = ["basic", "groups", "negative", "ranks", "zero_totals"]


def compat_csv(tmp_path, name, *, nboot=FROZEN_NBOOT, seed=777):
    e, g = synthetic(name)
    expr = read_expression(e)
    res = analyze(expr, read_gfags(g), nboot=nboot, seed=seed, fdrcut=0.05, compat_v1=True)
    out = tmp_path / f"{name}.csv"
    write_stat_csv(res, out, labels=expr.labels, fdrcut=0.05)
    return res, parse_stat(read_text(out))


@pytest.mark.parametrize("name", CASES)
def test_q4_compat_deterministic_layout_byte_exact_vs_frozen_oracle(tmp_path, name, equivalence):
    # RULE-001/002/003/052/053/072/073 in legacy form (truncation, NaN, case-sensitive groups).
    _, new = compat_csv(tmp_path, name)
    olds = [parse_stat(t) for t in frozen_runs(name)]
    assert all(masked(o) == masked(olds[0]) for o in olds)   # oracle self-consistency
    assert masked(new) == masked(olds[0])
    equivalence.record()


@pytest.mark.parametrize("name", CASES)
def test_q4_rule004_rule005_rule006_compat_p_within_4se_of_oracle_mean(tmp_path, name, equivalence):
    _, new = compat_csv(tmp_path, name)
    olds = [parse_stat(t) for t in frozen_runs(name)]
    for g in new.names():
        for col in ("P_N", "P_H"):
            ref = sum(fnum(o.cell(g, col)) for o in olds) / len(olds)
            assert_p_close(fnum(new.cell(g, col)), ref, FROZEN_NBOOT, plus_one=False,
                           ref_runs=len(olds), label=f"{name}/{g}/{col}")
    equivalence.record()


def test_q4_rule002_rule006_rule007_rule008_ranks_structural_rows_byte_exact(tmp_path, equivalence):
    # gA-gC: max ratio -> p 0; gF/gG NaN -> p 0; every H NaN -> p 0. Only gD/gE p_N vary.
    _, new = compat_csv(tmp_path, "ranks")
    old = parse_stat(frozen_runs("ranks")[0])
    for g in ("gA", "gB", "gC", "gF", "gG"):
        assert new.row(g) == old.row(g), g
    for g in ("gD", "gE"):
        n, o = new.row(g), old.row(g)
        assert n[:IDX["P_N"]] + n[IDX["FDRlo_N"]:] == o[:IDX["P_N"]] + o[IDX["FDRlo_N"]:], g
    equivalence.record()


def test_q4_rule004_compat_uses_legacy_nint_probe_row_mapping(tmp_path, equivalence):
    # ranks probes in file order R1,R2,R3,M1,L1,Z1; nint(r*5+1) gives rows 1 and 6 weight 0.1, others 0.2.
    # gD (obs 0.5): rows R1,R2,R3 exceed -> 0.5 ; gE (obs 0.25): + M1 -> 0.7 (uniform would be 2/3).
    probes = [(3, 1), (6, 2), (30, 10), (1, 1), (1, 3), (0, 0)]
    w = nint_row_weights(6)
    exp_d = exact_exceed_prob(probes, 1, 0.5, stat_n, weights=w, eps=0.0)
    exp_e = exact_exceed_prob(probes, 1, 0.25, stat_n, weights=w, eps=0.0)
    assert exp_d == pytest.approx((0.5, 0.5)) and exp_e == pytest.approx((0.7, 0.7))
    olds = [parse_stat(t) for t in frozen_runs("ranks")]
    # the frozen legacy runs agree with the analytic legacy null (validates the helper)
    for g, exp in (("gD", exp_d), ("gE", exp_e)):
        mean = sum(fnum(o.cell(g, "P_N")) for o in olds) / len(olds)
        assert_p_close(mean, exp, FROZEN_NBOOT * len(olds), plus_one=False, label=f"oracle {g}")
    res, _ = compat_csv(tmp_path, "ranks", nboot=20000)
    rows = {r.name: r for r in res.rows}
    assert_p_close(rows["gD"].p_n, exp_d, 20000, plus_one=False, label="compat gD")
    assert_p_close(rows["gE"].p_n, exp_e, 20000, plus_one=False, label="compat gE")
    equivalence.record()


class TestCompatSemantics:
    """Attribute-level checks of the legacy defects compat_v1 must reproduce."""

    def test_rule002_rule006_compat_nan_observed_gives_p_zero_and_star(self, tmp_path):
        res, _ = compat_csv(tmp_path, "ranks", nboot=1000)
        gF = {r.name: r for r in res.rows}["gF"]
        assert math.isnan(gF.n_alpha) and gF.p_n == 0.0 and gF.sig_n == "*"

    def test_rule006_compat_p_is_count_over_nboot(self, tmp_path):
        res, _ = compat_csv(tmp_path, "basic", nboot=1000)
        for r in res.rows:
            for p in (r.p_n, r.p_h):
                assert abs(p * 1000 - round(p * 1000)) < 1e-9

    def test_rule052_compat_groups_case_sensitive_and_truncated_to_40(self, tmp_path):
        res, _ = compat_csv(tmp_path, "groups", nboot=1000)
        assert [r.name for r in res.rows] == ["Apop", "apop", "APOP", "Long",
                                              "VeryLongGroupNameThatExceedsFortyCharact"]
        rows = {r.name: r for r in res.rows}
        assert (rows["Apop"].genes, rows["Apop"].n_alpha1) == (2, 200.0)   # duplicate G1 kept
        assert rows["VeryLongGroupNameThatExceedsFortyCharact"].genes == 2   # names merged

    def test_rule001_compat_ids_truncated_to_40_chars_collide(self, tmp_path):
        res, _ = compat_csv(tmp_path, "groups", nboot=1000)
        long_ = {r.name: r for r in res.rows}["Long"]
        # '..._one' (first 40 chars) matches p4 (7,3) and p5 (1,9) -> mean (4,6); + G2 (30,10)
        assert (long_.n_alpha1, long_.n_alpha2) == (34.0, 16.0)

    def test_rule008_compat_legacy_per_rank_fdr_not_bh(self, tmp_path):
        # 100 genes ratio i/101, groups X {G96} and Y {G95}, G=2. Legacy null (nint, row 100 at half
        # weight): p_X = 3.5/99 = .0354, p_Y = 4.5/99 = .0455. Per-rank thresholds .025/.05 ->
        # X 'NS', Y '*' (non-monotone). oracle (3 runs, nboot 100000): X 0.0350/0.0353/0.0346 NS,
        # Y 0.0442/0.0455/0.0450 '*'. Default-mode BH would flag both.
        from .helpers import make_inputs
        lines = [f"p{i} G{i} {i} {101 - i}" for i in range(1, 101)]
        e, g = make_inputs(tmp_path, lines, ["X G96", "Y G95"])
        res = analyze(read_expression(e), read_gfags(g), nboot=100000, seed=5, compat_v1=True)
        rows = {r.name: r for r in res.rows}
        assert rows["X"].p_n == pytest.approx(3.5 / 99, abs=0.003)
        assert rows["Y"].p_n == pytest.approx(4.5 / 99, abs=0.003)
        assert (rows["X"].ord_n, rows["Y"].ord_n) == (1, 2)
        assert (rows["X"].fdr_n_low, rows["Y"].fdr_n_low) == (pytest.approx(0.025), pytest.approx(0.05))
        assert (rows["X"].fdr_n_high, rows["Y"].fdr_n_high) == (pytest.approx(0.95), pytest.approx(0.975))
        assert (rows["X"].sig_n, rows["Y"].sig_n) == ("NS", "*")
