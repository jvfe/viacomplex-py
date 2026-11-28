"""Live dual execution against the 2009 binary (the `oracle` fixture).

These tests FAIL - never skip - when the binary is missing. They:
  1. prove the frozen fixtures are still what the binary produces (deterministic cells);
  2. compare compat_v1 with fresh oracle runs on the synthetic fixtures and on random datasets;
  3. pin the legacy facts that the default-mode tests rely on (error lines, sentinel, fallbacks),
     so an intended difference is always shown against a live legacy result.
"""

from __future__ import annotations

import numpy as np
import pytest

from .conftest import frozen_runs, synthetic
from .helpers import assert_p_close, fnum, make_inputs, masked, parse_stat, read_text
from viacomplex.io import InputFormatError, read_expression, read_gfags
from viacomplex.report import write_stat_csv
from viacomplex.stats import analyze

CASES = ["basic", "groups", "negative", "ranks", "zero_totals"]


def compat(tmp_path, e, g, *, nboot=5000, seed=3, fdrcut=0.05, name="compat.csv"):
    expr = read_expression(e)
    res = analyze(expr, read_gfags(g), nboot=nboot, seed=seed, fdrcut=fdrcut, compat_v1=True)
    out = tmp_path / name
    write_stat_csv(res, out, labels=expr.labels, fdrcut=fdrcut)
    return parse_stat(read_text(out))


# ----------------------------------------------------------------------------- 1. frozen == live
@pytest.mark.parametrize("name", CASES)
def test_oracle_frozen_fixture_matches_live_binary(oracle, name):
    # RULE-001/002/003/052/072/073: deterministic legacy output is stable across runs and time.
    live = parse_stat(oracle(*synthetic(name), nboot=1000))
    assert masked(live) == masked(parse_stat(frozen_runs(name)[0]))


# ----------------------------------------------------------------------------- 2. compat vs live
@pytest.mark.parametrize("name", CASES)
def test_q4_compat_vs_live_oracle(tmp_path, oracle, name, equivalence):
    # RULE-001..008, 052, 053, 072, 073 in legacy form; p-values statistically (RULE-004/005/006).
    e, g = synthetic(name)
    live = parse_stat(oracle(e, g, nboot=5000))
    new = compat(tmp_path, e, g)
    assert masked(new) == masked(live)
    for grp in new.names():
        for col in ("P_N", "P_H"):
            assert_p_close(fnum(new.cell(grp, col)), fnum(live.cell(grp, col)), 5000, plus_one=False,
                           ref_runs=1, k=4.5, label=f"{name}/{grp}/{col}")
    equivalence.record()


def _random_case(tmp_path, seed):
    rng = np.random.default_rng(seed)
    n_genes = 30
    expr = []
    for i in range(n_genes):
        for k in range(int(rng.integers(1, 4))):
            a, b = rng.gamma(2.0, 60.0, size=2).round(3)
            expr.append(f"pr{i}_{k} GN{i} {a} {b}")
    order = rng.permutation(len(expr))
    expr = [expr[i] for i in order]
    gf = []
    for gi in range(5):
        for gene in rng.choice(n_genes + 4, size=int(rng.integers(1, 10)), replace=True):
            gf.append(f"{['Alpha', 'beta', 'Gamma_x', 'DELTA', 'eps'][gi]} GN{gene}")
    rng.shuffle(gf)
    return make_inputs(tmp_path, expr, gf, header="Probe Symbol CondA CondB")


@pytest.mark.parametrize("seed", [11, 12, 13, 14])
def test_q4_rule001_rule002_rule003_rule052_compat_vs_live_oracle_random_inputs(tmp_path, oracle, seed,
                                                                                equivalence):
    e, g = _random_case(tmp_path, seed)
    live = parse_stat(oracle(e, g, nboot=1000))
    new = compat(tmp_path, e, g, nboot=1000)
    assert masked(new) == masked(live)
    equivalence.record()


@pytest.mark.parametrize("fdrcut", ["0.1", "0.0", "1.0"])
def test_q4_rule038_rule072_fdrcut_header_and_fdr_columns_vs_live_oracle(tmp_path, oracle, fdrcut,
                                                                         equivalence):
    # ranks: N p-values of gA-gC/gF/gG and all H p-values are structural (0), so the FDR columns
    # of those rows are deterministic for any fdrcut.
    e, g = synthetic("ranks")
    live = parse_stat(oracle(e, g, nboot=1000, fdrcut=float(fdrcut)))
    new = compat(tmp_path, e, g, nboot=1000, fdrcut=float(fdrcut))
    assert new.lines[6] == live.lines[6]
    for grp in ("gA", "gB", "gC", "gF", "gG"):
        assert new.row(grp) == live.row(grp), grp
    equivalence.record()


# ----------------------------------------------------------------------------- 3. legacy facts
def _expr(tmp_path, body, gf="Group Gene\nA G1\nA G2\n"):
    e = tmp_path / "e.dat"
    e.write_text(body)
    g = tmp_path / "g.dat"
    g.write_text(gf)
    return e, g


@pytest.mark.parametrize("body,line", [
    ("ID Gene X Y\np1 G1 1 2\np2 G2 3\np3 G3 4 5\n", 2),
    ("ID Gene X Y\np1 G1 1 2\np2 G2 abc 5\n", 2),
    ("ID Gene X Y\np1 G1 1 2\np2 G2 3 4\np3 G3 x 1\n", 3),
])
def test_rule050_rule066_bad_line_reported_with_same_line_number_as_legacy(tmp_path, oracle_raw, body, line,
                                                                           equivalence):
    e, g = _expr(tmp_path, body)
    run = oracle_raw(e, g)
    assert run.csv_text is None                                   # RULE-066: nothing written
    assert f"Error reading \"functional data\" file! ...line:{line:>6} ?" in run.console
    with pytest.raises(InputFormatError) as ei:
        read_expression(e)
    assert ei.value.line == line
    equivalence.record()


def test_rule050_legacy_rejects_exact_sentinel_minus_1e9(tmp_path, oracle_raw):
    # Legacy fact (suspected defect, not decided): a real -1e9 signal is rejected as unread.
    e, g = _expr(tmp_path, "ID Gene X Y\np1 G1 1 2\np2 G2 -1000000000 4\n")
    run = oracle_raw(e, g)
    assert run.csv_text is None and "line:     2" in run.console


def test_rule048_legacy_blank_mid_file_line_reports_the_following_line(tmp_path, oracle_raw):
    # Legacy fact: the blank record is skipped by the list-directed read of data line 2, which
    # consumes 'p2 ...'; data line 3 then hits EOF -> "line: 3". The default mode raises on the
    # blank line but its line number is not pinned (see the hand-back report).
    e, g = _expr(tmp_path, "ID Gene X Y\np1 G1 1 2\n\np2 G2 3 4\n")
    run = oracle_raw(e, g)
    assert run.csv_text is None and "line:     3" in run.console


def test_rule048_legacy_trailing_blank_line_is_an_error(tmp_path, oracle_raw):
    # Legacy fact: the A1000 pre-count includes a trailing empty line, so the list-directed read
    # hits EOF and reports it (not pinned for the default mode; see the hand-back report).
    e, g = _expr(tmp_path, "ID Gene X Y\np1 G1 1 2\np2 G2 3 4\n\n")
    run = oracle_raw(e, g)
    assert run.csv_text is None and "line:     3" in run.console


def test_rule048_rule066_legacy_header_only_files(tmp_path, oracle_raw):
    e, g = _expr(tmp_path, "ID Gene X Y\n")
    run = oracle_raw(e, g)
    assert run.csv_text is None and 'Error in "functional data" file format' in run.console
    e, g = _expr(tmp_path, "ID Gene X Y\np1 G1 1 2\n", gf="Group Gene\n")
    run = oracle_raw(e, g)
    assert run.csv_text is None and 'Error in "gfags data" file format' in run.console


def test_rule051_legacy_one_token_gfag_line_aborts(tmp_path, oracle_raw):
    # BUSINESS_RULES says the pairing "silently shifts"; the binary actually aborts at EOF.
    e, g = _expr(tmp_path, "ID Gene X Y\np1 G1 1 2\np2 G2 3 4\n", gf="Group Gene\nA G1\nB\nA G2\n")
    run = oracle_raw(e, g)
    assert run.csv_text is None and 'Error reading "gfags data" file' in run.console


def test_rule047_legacy_slash_warns_prompts_then_fails(tmp_path, oracle_raw):
    # Q5 makes '/' ordinary (test_io.py); legacy warns, prompts, and (answer n) still fails.
    e, g = _expr(tmp_path, "ID Gene X Y\np1 G1 1 2\np2 G1/G2 3 4\n")
    run = oracle_raw(e, g, extra_stdin="")
    assert run.csv_text is None
    assert "slash(/) in line:     2?" in run.console and "Abort (y/n)?" in run.console


def test_rule053_legacy_duplicate_warning_and_double_count(tmp_path, oracle):
    e, g = _expr(tmp_path, "ID Gene X Y\np1 G1 10 5\np2 G2 1 1\n", gf="Group Gene\nA G1\nA G2\nA G1\n")
    row = parse_stat(oracle(e, g)).row("A")
    assert row[1:6] == ["       3.0", "       3.0", " ", "     21.00", "     11.00"]


def test_rule046_legacy_unknown_idmode_rejected_by_set_and_ensembl_falls_back(tmp_path, oracle):
    # `set idmode emblgene` is accepted but stat then uses gfag_symbol.ini (BASELINE confirms).
    e, _ = _expr(tmp_path, "ID Gene X Y\np1 AIFM1 1 2\np2 ENSG00000156709 3 4\n")
    p = parse_stat(oracle(e, None, idmode="emblgene"))
    assert p.footer_value("No. of matched gene/probe pairs:").strip() == "1"
    assert ("Apoptosis", "ENSG00000156709") not in p.not_found()
