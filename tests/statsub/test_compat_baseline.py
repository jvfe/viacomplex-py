"""Equivalence against the recorded BASELINE (analysis/viacomplex/oracle/baseline/stat/).

Input: expression_a_b.dat (54,613 probes), built-in GFAG list per idmode, nboot 5000, fdrcut 0.05,
3 legacy runs per idmode. Missing baseline files FAIL (never skip).

compat_v1 (Q4) must reproduce every deterministic byte; p-values are compared statistically
(legacy p = count/nboot, unseeded). Zero-match idmodes (unigene/uniprot/refseq/entrez) have
structural p = 0 everywhere, so every cell is compared byte-exact.

Default mode: RULE-001 contract vs BASELINE - the deterministic columns of the symbol run
are unchanged by Q2a-Q2h (all 394 genes match, every m >= 15).
"""

from __future__ import annotations

import pytest

from .conftest import IDMODES, require_file
from .helpers import (DETERMINISTIC, IDX, assert_p_close, fnum, masked, parse_stat, read_text,
                     without_seed_line)
from viacomplex.cli import main
from viacomplex.io import gfag_file_for, read_expression, read_gfags
from viacomplex.report import write_stat_csv
from viacomplex.stats import analyze

NBOOT = 5000
ZERO_MATCH = {"unigene", "uniprot", "refseq", "entrez"}


def baseline_runs(baseline_dir, mode):
    return [parse_stat(read_text(require_file(baseline_dir / f"stat_{mode}_run{k}.csv")))
            for k in (1, 2, 3)]


@pytest.fixture(scope="module")
def compat_outputs(tmp_path_factory):
    """One compat_v1 CLI run per idmode (cached for the module)."""
    from .conftest import SAMPLE_EXPR
    expr = require_file(SAMPLE_EXPR)
    d = tmp_path_factory.mktemp("compat_baseline")
    out = {}
    for mode in IDMODES:
        target = d / f"stat_{mode}.csv"
        rc = main(["stat", str(expr), "--idmode", mode, "--compat-v1", "--nboot", str(NBOOT),
                   "--seed", "20091", "--statfile", str(target)])
        assert rc == 0, mode
        out[mode] = parse_stat(read_text(target))
    return out


@pytest.mark.parametrize("mode", IDMODES)
def test_baseline_rule004_legacy_runs_agree_on_deterministic_columns(baseline_dir, mode):
    # Sanity on the oracle itself: the 3 recorded runs differ only in p-derived cells.
    r1, r2, r3 = baseline_runs(baseline_dir, mode)
    assert masked(r1) == masked(r2) == masked(r3)


@pytest.mark.parametrize("mode", IDMODES)
def test_q4_compat_deterministic_columns_byte_exact(compat_outputs, baseline_dir, mode, equivalence):
    # RULE-001 (40-char truncation, exact match), RULE-002/003 (NaN printed 'NaN'), RULE-046
    # (Ensembl -> symbol list), RULE-052 (case-sensitive groups), RULE-072/073 (layout, not-found).
    new = compat_outputs[mode]
    old = baseline_runs(baseline_dir, mode)[0]
    assert masked(new) == masked(old)
    equivalence.record()


@pytest.mark.parametrize("mode", sorted(ZERO_MATCH))
def test_q4_rule002_rule006_rule008_zero_match_modes_fully_byte_exact(compat_outputs, baseline_dir,
                                                                      mode, equivalence):
    # Every GFAG has m=0 -> N/H NaN -> p 0.0000 (count/nboot), all tied: ORD 10.000,
    # FDR 0.0500/0.9500, SIG '*' (the legacy false positives that Q2a/Q2b/Q2e fix in default mode).
    new = compat_outputs[mode]
    old = baseline_runs(baseline_dir, mode)[0]
    assert without_seed_line(new.lines) == old.lines
    equivalence.record()


@pytest.mark.parametrize("mode", ["symbol", "emblpeptide", "emblgene"])
def test_q4_rule004_rule005_rule006_compat_p_values_match_legacy_distribution(compat_outputs, baseline_dir,
                                                                              mode, equivalence):
    new = compat_outputs[mode]
    olds = baseline_runs(baseline_dir, mode)
    for name in new.names():
        for col in ("P_N", "P_H"):
            ref = sum(fnum(o.cell(name, col)) for o in olds) / len(olds)
            assert_p_close(fnum(new.cell(name, col)), ref, NBOOT, plus_one=False, ref_runs=len(olds),
                           label=f"{mode}/{name}/{col}")
    equivalence.record()


@pytest.mark.parametrize("mode", ["symbol", "emblpeptide", "emblgene"])
def test_q4_rule007_rule008_compat_fdr_columns_consistent_with_own_ranks(compat_outputs, mode):
    # Legacy FDR definitions (statsub.f90:510-539): low = a*ORD/G, high = 1 - a*desc/G,
    # '*' if p < low, '#' if p > high (per-rank, strict), else NS.
    p = compat_outputs[mode]
    G = len(p.rows)
    for col_p, lo, hi, ordc, sig in (("P_N", "FDRlo_N", "FDRhi_N", "ORD_N", "SIG_N"),
                                     ("P_H", "FDRlo_H", "FDRhi_H", "ORD_H", "SIG_H")):
        ps = [fnum(r[IDX[col_p]]) for r in p.rows]
        for r in p.rows:
            pv = fnum(r[IDX[col_p]])
            asc = sorted(ps)
            rank = max(i + 1 for i, v in enumerate(asc) if v == pv)
            desc = G + 1 - min(i + 1 for i, v in enumerate(asc) if v == pv)
            assert fnum(r[IDX[ordc]]) == rank
            assert fnum(r[IDX[lo]]) == pytest.approx(0.05 * rank / G, abs=5e-5)
            assert fnum(r[IDX[hi]]) == pytest.approx(1 - 0.05 * desc / G, abs=5e-5)
            exp = "*" if pv < 0.05 * rank / G else ("#" if pv > 1 - 0.05 * desc / G else "NS")
            assert r[IDX[sig]].strip() == exp


# ----------------------------------------------------------------------------- default mode
@pytest.fixture(scope="module")
def default_symbol(tmp_path_factory):
    from .conftest import SAMPLE_EXPR
    expr = read_expression(require_file(SAMPLE_EXPR))
    res = analyze(expr, read_gfags(gfag_file_for("symbol")), nboot=1000, seed=1)
    out = tmp_path_factory.mktemp("default_baseline") / "stat.csv"
    write_stat_csv(res, out, labels=expr.labels, fdrcut=0.05)
    return res, parse_stat(read_text(out))


def test_rule001_rule002_rule003_default_symbol_deterministic_columns_equal_baseline(
        default_symbol, baseline_dir, equivalence):
    _, new = default_symbol
    old = baseline_runs(baseline_dir, "symbol")[0]
    assert new.names() == old.names()
    for name in old.names():
        for col in DETERMINISTIC:
            assert new.cell(name, col) == old.cell(name, col), (name, col)
    assert new.lines[1:new.header_idx + 1] == old.lines[1:old.header_idx + 1]   # line 0: v2 title (D-48)
    assert without_seed_line(new.footer) == old.footer
    equivalence.record()


def test_rule072_default_symbol_counts(default_symbol):
    res, _ = default_symbol
    assert (res.n_probes, res.n_gfag_rows, res.n_matched, res.not_found) == (54613, 394, 394, [])
    assert [r.genes for r in res.rows] == [86, 15, 38, 24, 27, 19, 35, 39, 31, 80]


def test_rule002_rule006_q2a_default_entrez_zero_match_is_all_na(baseline_dir, tmp_path, equivalence):
    from .conftest import SAMPLE_EXPR
    expr = read_expression(require_file(SAMPLE_EXPR))
    res = analyze(expr, read_gfags(gfag_file_for("entrez")), nboot=1000, seed=1)
    out = tmp_path / "stat.csv"
    write_stat_csv(res, out, labels=expr.labels, fdrcut=0.05)
    new, old = parse_stat(read_text(out)), baseline_runs(baseline_dir, "entrez")[0]
    assert (res.n_matched, len(res.not_found)) == (0, 394)
    for name in old.names():
        r = new.row(name)
        o = old.row(name)
        assert r[:6] + r[8:9] == o[:6] + o[8:9]     # GENES 86.0 ..., M 0.0, sums 0.00 (H1/H2 not pinned)
        assert r[IDX["N_Alpha"]].strip() == r[IDX["H_Alpha"]].strip() == "NA"
        assert r[IDX["SIG_N"]].strip() == r[IDX["SIG_H"]].strip() == "NA"
    # identical WARNING block and the 394 not-found pairs in GFAG-file order
    assert new.not_found() == old.not_found()
    assert without_seed_line(new.footer) == old.footer
    equivalence.record()
