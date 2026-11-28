"""Property tests (plain parametrization over fixed random datasets; no extra dependency).

Brief §6 Phase 1 properties: N_alpha in [0,1] for non-negative input; ranks invariant to input
order; seeded output reproducible. Plus structural invariants of RULE-006/007/008.
"""

from __future__ import annotations

import math

import numpy as np
import pytest

from .conftest import ranks_without_zero_gene, synthetic
from .helpers import make_inputs
from viacomplex.io import read_expression, read_gfags
from viacomplex.stats import MIN_DEFINED, analyze

SEEDS = list(range(8))


def random_dataset(tmp_path, seed, *, n_genes=40, n_groups=6, allow_zero=True):
    rng = np.random.default_rng(1000 + seed)
    lines = []
    for i in range(n_genes):
        for k in range(int(rng.integers(1, 4))):            # 1-3 probes per gene
            a, b = rng.gamma(2.0, 50.0, size=2).round(3)
            if allow_zero and rng.random() < 0.05:
                a = 0.0
            lines.append(f"p{i}_{k} G{i} {a} {b}")
    rows = []
    for gi in range(n_groups):
        size = int(rng.integers(1, 9))
        for gene in rng.choice(n_genes + 5, size=size, replace=True):  # some genes are absent
            rows.append(f"Grp{gi} G{gene}")
    return make_inputs(tmp_path, lines, rows)


def run(e, g, **kw):
    kw.setdefault("nboot", 1000)
    kw.setdefault("seed", 5)
    return analyze(read_expression(e), read_gfags(g), **kw)


@pytest.mark.parametrize("seed", SEEDS)
def test_rule002_n_alpha_in_unit_interval_for_nonnegative_signals(tmp_path, seed):
    for r in run(*random_dataset(tmp_path, seed)).rows:
        assert math.isnan(r.n_alpha) or 0.0 <= r.n_alpha <= 1.0


@pytest.mark.parametrize("seed", SEEDS)
def test_rule002_rule003_nan_iff_documented_conditions(tmp_path, seed):
    # Q2a: N NaN iff N1+N2 == 0. Q2b: H NaN if m <= 1 or a total is 0.
    for r in run(*random_dataset(tmp_path, seed)).rows:
        assert math.isnan(r.n_alpha) == (r.n_alpha1 + r.n_alpha2 == 0)
        if r.m_alpha <= 1 or r.n_alpha1 == 0 or r.n_alpha2 == 0:
            assert math.isnan(r.h_alpha)
        assert (r.sig_n == "NA") == math.isnan(r.n_alpha) == math.isnan(r.p_n)
        assert (r.sig_h == "NA") == math.isnan(r.h_alpha) == math.isnan(r.p_h)


@pytest.mark.parametrize("seed", SEEDS)
def test_rule001_counts_consistent(tmp_path, seed):
    e, g = random_dataset(tmp_path, seed)
    res = run(e, g)
    # 2026-11-28 (RULE-053 count once): n_gfag_rows counts the rows kept; repeats are listed apart.
    assert res.n_gfag_rows + len(res.duplicates) == len(read_gfags(g))
    assert len({(gr.casefold(), gene) for gr, gene in read_gfags(g)}) == res.n_gfag_rows
    assert sum(r.genes for r in res.rows) == res.n_gfag_rows
    assert sum(r.m_alpha for r in res.rows) == res.n_matched
    assert res.n_gfag_rows - res.n_matched == len(res.not_found)
    for r in res.rows:
        assert 0 <= r.m_alpha <= r.genes


@pytest.mark.parametrize("seed", SEEDS)
def test_rule006_p_in_range_and_on_the_plus_one_grid(tmp_path, seed):
    # 2026-11-28: conditioned on defined draws -> p and p_low on the (count+1)/(n_def+1) grid;
    # defined iff the observed value is defined and n_def >= min(100, nboot).
    nb = 1000
    for r in run(*random_dataset(tmp_path, seed), nboot=nb).rows:
        for obs, p, pl, nd in ((r.n_alpha, r.p_n, r.p_n_low, r.n_def_n),
                               (r.h_alpha, r.p_h, r.p_h_low, r.n_def_h)):
            assert 0 <= nd <= nb
            assert math.isnan(p) == math.isnan(pl) == (math.isnan(obs) or nd < min(MIN_DEFINED, nb))
            if not math.isnan(p):
                for v in (p, pl):
                    assert 1 / (nd + 1) - 1e-15 <= v <= 1.0
                    assert abs(v * (nd + 1) - round(v * (nd + 1))) < 1e-6
                # strict tails: above + below <= defined draws (ties in neither)
                assert round(p * (nd + 1)) - 1 + round(pl * (nd + 1)) - 1 <= nd


def _check_ranks_and_bh(rows, alpha, p_attr, ord_attr, sig_attr, lo_attr, hi_attr, low_attr):
    valid = [r for r in rows if not math.isnan(getattr(r, p_attr))]
    G = len(valid)
    ps = sorted(getattr(r, p_attr) for r in valid)
    for r in valid:
        p = getattr(r, p_attr)
        asc = max(i + 1 for i, v in enumerate(ps) if v == p)          # RULE-007 largest tied rank
        desc = G + 1 - min(i + 1 for i, v in enumerate(ps) if v == p)
        assert getattr(r, ord_attr) == asc
        assert getattr(r, lo_attr) == pytest.approx(alpha * asc / G)
        assert getattr(r, hi_attr) == pytest.approx(1 - alpha * desc / G)
    # BH step-up (Q2f): reference implementation. 2026-11-28: '#' is BH on p_low (lower-tail p
    # conditioned on defined draws) over the same G rows, not on 1 - p; '*' wins.
    kstar = max([k for k in range(1, G + 1) if ps[k - 1] <= k * alpha / G], default=0)
    qs = sorted(getattr(r, low_attr) for r in valid)
    kq = max([k for k in range(1, G + 1) if qs[k - 1] <= k * alpha / G], default=0)
    for r in valid:
        p = getattr(r, p_attr)
        star = kstar > 0 and p <= ps[kstar - 1]
        hash_ = kq > 0 and getattr(r, low_attr) <= qs[kq - 1]
        expect = "*" if star else ("#" if hash_ else "NS")
        assert getattr(r, sig_attr) == expect, (r.name, p, expect)


@pytest.mark.parametrize("seed", SEEDS)
@pytest.mark.parametrize("alpha", [0.05, 0.3])
def test_rule007_rule008_ranks_fdr_and_bh_match_reference(tmp_path, seed, alpha):
    rows = run(*random_dataset(tmp_path, seed, n_groups=10), fdrcut=alpha).rows
    _check_ranks_and_bh(rows, alpha, "p_n", "ord_n", "sig_n", "fdr_n_low", "fdr_n_high", "p_n_low")
    _check_ranks_and_bh(rows, alpha, "p_h", "ord_h", "sig_h", "fdr_h_low", "fdr_h_high", "p_h_low")


@pytest.mark.parametrize("seed", SEEDS)
def test_rule008_bh_flags_are_monotone_in_their_p(tmp_path, seed):
    # '*' is monotone in p (p_up); 2026-11-28: '#' is monotone in p_low, not in p, since each row
    # has its own n_def.
    rows = [r for r in run(*random_dataset(tmp_path, seed, n_groups=10), fdrcut=0.3).rows
            if r.sig_n != "NA"]
    for a in rows:
        for b in rows:
            if a.sig_n == "*" and b.p_n <= a.p_n:
                assert b.sig_n == "*"
            if a.sig_n == "#" and b.p_n_low <= a.p_n_low:
                assert b.sig_n == "#"  # alpha < 0.5 here, so no row can qualify for both tails


@pytest.mark.parametrize("perm_seed", [0, 1, 2, 3])
def test_rule007_rule052_ranks_invariant_to_gfag_and_expression_row_order(tmp_path, perm_seed):
    # ranks fixture: p-values are structural (max-ratio ties / far-apart values), so ORD and SIG
    # must not depend on the order of input rows, only on the data.
    # 2026-11-28 (conditioned on defined draws): with the zero-total gene Z1 in the pool the
    # max-ratio groups get seed-dependent n_def and their relative ORD is not structural; the
    # zero-free variant keeps the exact tie (n_def = nboot), so ORD is compared on it.
    e, g = ranks_without_zero_gene(tmp_path / "in")
    base = {r.name: r for r in run(e, g, nboot=5000).rows}
    rng = np.random.default_rng(perm_seed)
    elines = e.read_text().splitlines()
    glines = g.read_text().splitlines()
    eb, gb = elines[1:], glines[1:]
    eb = [eb[i] for i in rng.permutation(len(eb))]
    gb = [gb[i] for i in rng.permutation(len(gb))]
    (tmp_path / "e.dat").write_text("\n".join([elines[0]] + eb) + "\n")
    (tmp_path / "g.dat").write_text("\n".join([glines[0]] + gb) + "\n")
    perm = {r.name: r for r in run(tmp_path / "e.dat", tmp_path / "g.dat", nboot=5000, seed=99).rows}
    assert set(perm) == set(base)
    for name, r in base.items():
        q = perm[name]
        for f in ("genes", "m_alpha", "n_alpha1", "n_alpha2", "n_alpha", "sig_n", "sig_h"):
            assert getattr(q, f) == getattr(r, f) or (
                isinstance(getattr(r, f), float) and math.isnan(getattr(r, f)) and math.isnan(getattr(q, f)))
        assert (math.isnan(q.ord_n) and math.isnan(r.ord_n)) or q.ord_n == r.ord_n


@pytest.mark.parametrize("perm_seed", [0, 1, 2, 3])
def test_rule007_rule052_sig_invariant_to_row_order_with_zero_total_gene(tmp_path, perm_seed):
    # 2026-11-28: on the original ranks fixture (Z1 in the pool) SIG and the ORD of gD/gE are still
    # structural; gA..gC keep ORD within {1, 2, 3}.
    e, g = synthetic("ranks")
    base = {r.name: r for r in run(e, g, nboot=5000).rows}
    rng = np.random.default_rng(perm_seed)
    elines, glines = e.read_text().splitlines(), g.read_text().splitlines()
    eb = [elines[1:][i] for i in rng.permutation(len(elines) - 1)]
    gb = [glines[1:][i] for i in rng.permutation(len(glines) - 1)]
    (tmp_path / "e.dat").write_text("\n".join([elines[0]] + eb) + "\n")
    (tmp_path / "g.dat").write_text("\n".join([glines[0]] + gb) + "\n")
    perm = {r.name: r for r in run(tmp_path / "e.dat", tmp_path / "g.dat", nboot=5000, seed=99).rows}
    assert {n: r.sig_n for n, r in perm.items()} == {n: r.sig_n for n, r in base.items()}
    for res in (base, perm):
        assert (res["gD"].ord_n, res["gE"].ord_n) == (4, 5)
        assert max(res[n].ord_n for n in ("gA", "gB", "gC")) == 3


@pytest.mark.parametrize("seed", SEEDS[:4])
def test_rule001_deterministic_columns_invariant_to_expression_row_order(tmp_path, seed):
    e, g = random_dataset(tmp_path, seed)
    base = run(e, g).rows
    lines = e.read_text().splitlines()
    body = lines[1:][::-1]
    e2 = tmp_path / "rev.dat"
    e2.write_text("\n".join([lines[0]] + body) + "\n")
    rev = run(e2, g).rows
    for a, b in zip(base, rev):
        assert a.name == b.name and a.genes == b.genes and a.m_alpha == b.m_alpha
        for f in ("n_alpha1", "n_alpha2", "n_alpha", "h_alpha1", "h_alpha2", "h_alpha"):
            x, y = getattr(a, f), getattr(b, f)
            assert (math.isnan(x) and math.isnan(y)) or x == pytest.approx(y, rel=1e-12, abs=1e-12)
