"""viacomplex.cli.main: `viacomplex stat <expr> [gfagfile] [options]`.

Legacy: ViaComplex_cl.f90:105-414 (`set` validation) and statsub.f90:60-82 (GFAG file choice).
  RULE-037 nboot integer in [1000, 100000], default 5000
  RULE-038 fdrcut in [0, 1], default 0.05
  RULE-044 idmode in 7 case-sensitive values, default symbol
  RULE-046/Q2g Ensembl idmodes use their own lists; gfagfile overrides idmode
  RULE-043/Q5  statfile may not resolve to an input file or any *.ini file
  RULE-066/067 errors: exit 1 (input) / 2 (usage), nothing written; success overwrites
"""

from __future__ import annotations

import os
import stat
import re
import shutil
from pathlib import Path

import pytest

from .conftest import ranks_without_zero_gene, require_file, shipped, synthetic
from .helpers import parse_stat, read_text
from viacomplex.cli import main

IDMODE_FILES = {
    "symbol": "gfag_symbol.ini", "unigene": "gfag_unigene.ini", "uniprot": "gfag_uniprot.ini",
    "refseq": "gfag_refseq.ini", "entrez": "gfag_entrez.ini",
    "emblpeptide": "gfag_emblpep.ini", "emblgene": "gfag_emblgene.ini",
}


def call(argv) -> int:
    try:
        return int(main(argv))
    except SystemExit as exc:   # tolerate argparse-style exits; the code is what matters
        return int(exc.code if isinstance(exc.code, int) else 2)


@pytest.fixture
def work(tmp_path, monkeypatch):
    """cwd = tmp dir holding expr.dat / gfags.dat copied from fixtures/synthetic/ranks."""
    e, g = synthetic("ranks")
    shutil.copy(e, tmp_path / "expr.dat")
    shutil.copy(g, tmp_path / "gfags.dat")
    monkeypatch.chdir(tmp_path)
    return tmp_path


def drop_zero_gene(work) -> None:
    """Replace work/expr.dat by the ranks fixture without Z1 (0,0). 2026-11-28 (p conditioned on
    defined draws): then n_def = nboot and gA's p is exactly 1/(nboot+1)."""
    ranks_without_zero_gene(work / "nozero")
    shutil.copy(work / "nozero" / "expr.dat", work / "expr.dat")


def gA_p(path) -> str:
    return parse_stat(read_text(path)).cell("gA", "P_N").strip()


# ----------------------------------------------------------------------------- defaults
class TestDefaults:
    def test_rule037_rule038_defaults_nboot_5000_fdrcut_005_statfile_stat_csv(self, work):
        drop_zero_gene(work)   # 2026-11-28: so that gA's p is 1/(nboot+1) exactly
        assert call(["stat", "expr.dat", "gfags.dat", "--seed", "1"]) == 0
        out = work / "stat.csv"
        assert out.is_file()
        p = parse_stat(read_text(out))
        assert "FDR:0.050;FDR:0.950" in p.lines[6]
        assert gA_p(out) == "0.0002"        # 1/(5000+1): nboot defaulted to 5000

    def test_rule044_default_idmode_symbol_uses_bundled_symbol_list(self, tmp_path, monkeypatch):
        monkeypatch.chdir(tmp_path)
        e = _multi_namespace_expr(tmp_path)
        assert call(["stat", str(e), "--nboot", "1000", "--seed", "1"]) == 0
        assert _matched(tmp_path / "stat.csv") == _expected_matched("gfag_symbol.ini")


# ----------------------------------------------------------------------------- nboot
class TestNboot:
    @pytest.mark.parametrize("value,shown", [("1000", "0.0010"), ("100000", "0.0000")])
    def test_rule037_bounds_are_inclusive(self, work, value, shown):
        # 2026-11-28 (conditioned on defined draws): gA's p is 1/(n_def+1); without the zero-total
        # gene n_def = nboot, so p = 1/1001 -> 0.0010 and 1/100001 -> 0.0000 pin the nboot used.
        drop_zero_gene(work)
        assert call(["stat", "expr.dat", "gfags.dat", "--nboot", value, "--seed", "3"]) == 0
        assert gA_p(work / "stat.csv") == shown

    @pytest.mark.parametrize("value", ["999", "100001", "500", "0", "-5000", "abc", "5000.5", ""])
    def test_rule037_out_of_range_or_non_integer_rejected_exit_2(self, work, value, capsys):
        assert call(["stat", "expr.dat", "gfags.dat", "--nboot", value]) == 2
        assert not (work / "stat.csv").exists()
        cap = capsys.readouterr()
        assert (cap.out + cap.err).strip()


# ----------------------------------------------------------------------------- fdrcut
class TestFdrcut:
    @pytest.mark.parametrize("value,hdr", [("0", "FDR:0.000;FDR:1.000"), ("1", "FDR:1.000;FDR:0.000"),
                                           ("0.1", "FDR:0.100;FDR:0.900")])
    def test_rule038_bounds_inclusive_and_value_used(self, work, value, hdr):
        assert call(["stat", "expr.dat", "gfags.dat", "--fdrcut", value, "--nboot", "1000"]) == 0
        assert hdr in parse_stat(read_text(work / "stat.csv")).lines[6]

    @pytest.mark.parametrize("value", ["-0.01", "1.5", "1.0001", "abc", ""])
    def test_rule038_out_of_range_or_non_numeric_rejected_exit_2(self, work, value, capsys):
        assert call(["stat", "expr.dat", "gfags.dat", "--fdrcut", value]) == 2
        assert not (work / "stat.csv").exists()
        cap = capsys.readouterr()
        assert (cap.out + cap.err).strip()


# ----------------------------------------------------------------------------- idmode
def _list_rows(fname):
    rows = shipped(fname).read_text().replace("\r", "").split("\n")[1:]
    return [tuple(r.split()[:2]) for r in rows if r.strip()]


def _first_genes(fname, k):
    return list(dict.fromkeys(g for _, g in _list_rows(fname)))[:k]


def _multi_namespace_expr(tmp_path):
    """Expression holding the first k distinct genes of the k-th idmode's list, so the number of
    matched GFAG rows identifies which list a run used (see _expected_matched)."""
    lines = ["ID Gene A B"]
    for k, (mode, fname) in enumerate(IDMODE_FILES.items(), start=1):
        for j, gene in enumerate(_first_genes(fname, k)):
            lines.append(f"{mode}_{j} {gene} {10 + j} {5 + k}")
    p = tmp_path / "multi.dat"
    p.write_text("\n".join(lines) + "\n")
    return p


def _expected_matched(fname):
    present = {g for k, f in enumerate(IDMODE_FILES.values(), start=1) for g in _first_genes(f, k)}
    return sum(1 for _, g in _list_rows(fname) if g in present)


def _matched(path) -> int:
    return int(parse_stat(read_text(path)).footer_value("No. of matched gene/probe pairs:"))


def test_rule046_multi_namespace_fixture_discriminates_lists():
    counts = [_expected_matched(f) for f in IDMODE_FILES.values()]
    assert len(set(counts)) == 7, counts


class TestIdmode:
    @pytest.mark.parametrize("mode", list(IDMODE_FILES))
    def test_rule044_rule046_q2g_each_idmode_selects_its_own_list(self, tmp_path, monkeypatch, mode):
        monkeypatch.chdir(tmp_path)
        e = _multi_namespace_expr(tmp_path)
        assert call(["stat", str(e), "--idmode", mode, "--nboot", "1000", "--seed", "1"]) == 0
        p = parse_stat(read_text(tmp_path / "stat.csv"))
        assert _matched(tmp_path / "stat.csv") == _expected_matched(IDMODE_FILES[mode])
        assert p.footer_value("No. of genes in all GFAGs:").strip() == "394"

    @pytest.mark.parametrize("mode", ["emblgene", "emblpeptide"])
    def test_rule046_compat_v1_ensembl_modes_fall_back_to_symbol_list(self, tmp_path, monkeypatch, mode):
        # Legacy (BASELINE): emblpeptide/emblgene silently use gfag_symbol.ini. Compat only.
        monkeypatch.chdir(tmp_path)
        e = _multi_namespace_expr(tmp_path)
        assert call(["stat", str(e), "--idmode", mode, "--compat-v1", "--nboot", "1000", "--seed", "1"]) == 0
        assert _matched(tmp_path / "stat.csv") == _expected_matched("gfag_symbol.ini")

    @pytest.mark.parametrize("mode", ["emblp", "emblg", "Symbol", "ENTREZ", "gene", ""])
    def test_rule044_unknown_or_wrong_case_idmode_rejected_exit_2(self, work, mode, capsys):
        assert call(["stat", "expr.dat", "--idmode", mode]) == 2
        assert not (work / "stat.csv").exists()
        cap = capsys.readouterr()
        assert (cap.out + cap.err).strip()

    def test_rule046_explicit_gfagfile_overrides_idmode(self, work):
        assert call(["stat", "expr.dat", "gfags.dat", "--idmode", "entrez", "--nboot", "1000"]) == 0
        p = parse_stat(read_text(work / "stat.csv"))
        assert p.names() == ["gA", "gB", "gC", "gD", "gE", "gF", "gG"]
        assert p.footer_value("No. of genes in all GFAGs:").strip() == "7"


# ----------------------------------------------------------------------------- statfile
class TestStatfile:
    def test_rule067_custom_statfile_path(self, work):
        (work / "out").mkdir()
        assert call(["stat", "expr.dat", "gfags.dat", "--statfile", "out/res.csv", "--nboot", "1000"]) == 0
        assert (work / "out" / "res.csv").is_file()
        assert not (work / "stat.csv").exists()

    @pytest.mark.parametrize("target", ["expr.dat", "gfags.dat", "./expr.dat", "sub/../gfags.dat",
                                        "codes.ini", "gfag_symbol.ini", "new_file.ini", "sub/x.ini"])
    def test_rule043_q5_refuses_statfile_resolving_to_input_or_ini(self, work, target, capsys):
        (work / "sub").mkdir()
        (work / "codes.ini").write_text("ORIGINAL\n")
        (work / "gfag_symbol.ini").write_text("ORIGINAL\n")
        before = {p.name: p.read_bytes() for p in work.iterdir() if p.is_file()}
        assert call(["stat", "expr.dat", "gfags.dat", "--statfile", target, "--nboot", "1000"]) == 2
        after = {p.name: p.read_bytes() for p in work.iterdir() if p.is_file()}
        assert after == before
        assert not (work / "sub" / "x.ini").exists()
        cap = capsys.readouterr()
        assert (cap.out + cap.err).strip()

    def test_rule043_q5_refuses_absolute_path_to_input(self, work):
        assert call(["stat", "expr.dat", "gfags.dat", "--statfile", str(work / "expr.dat")]) == 2

    def test_rule043_q5_refuses_symlink_to_input(self, work):
        os.symlink(work / "expr.dat", work / "link.csv")
        before = (work / "expr.dat").read_bytes()
        assert call(["stat", "expr.dat", "gfags.dat", "--statfile", "link.csv", "--nboot", "1000"]) == 2
        assert (work / "expr.dat").read_bytes() == before

    def test_rule067_success_overwrites_existing_statfile(self, work):
        (work / "stat.csv").write_text("STALE\n")
        assert call(["stat", "expr.dat", "gfags.dat", "--nboot", "1000"]) == 0
        assert read_text(work / "stat.csv").startswith("ViaComplex V.2.0")


# ----------------------------------------------------------------------------- errors
class TestInputErrors:
    @pytest.mark.parametrize("expr_body,line", [
        ("p1 G1 1 2\np2 G2 3 4\np3 G3 5 6\np4 G4 7 8\np5 G5 9 10\np6 G6 11\n", 6),
        ("p1 G1 1 2\np2 G2 3 4\np3 G3 5 6\np4 G4 7 8\np5 G5 9 10\np6 G6 11 12\np7 G7 x 1\n", 7),
    ])
    def test_rule050_rule066_bad_expression_line_exit_1_with_line_number_nothing_written(
            self, work, capsys, expr_body, line):
        (work / "expr.dat").write_text("ID Gene A B\n" + expr_body)
        (work / "stat.csv").write_text("PREVIOUS RESULTS\n")
        assert call(["stat", "expr.dat", "gfags.dat", "--nboot", "1000"]) == 1
        assert (work / "stat.csv").read_text() == "PREVIOUS RESULTS\n"   # RULE-067: old file kept
        cap = capsys.readouterr()
        assert re.search(rf"\b{line}\b", cap.out + cap.err)

    def test_rule051_rule066_bad_gfag_line_exit_1_with_line_number(self, work, capsys):
        (work / "gfags.dat").write_text("Group Gene\ngA R1\ngB R2\ngC\ngD M1\n")
        assert call(["stat", "expr.dat", "gfags.dat", "--nboot", "1000"]) == 1
        assert not (work / "stat.csv").exists()
        cap = capsys.readouterr()
        assert re.search(r"\b3\b", cap.out + cap.err)

    @pytest.mark.parametrize("which", ["expr", "gfag"])
    def test_rule048_rule066_header_only_input_exit_1_nothing_written(self, work, which):
        name = "expr.dat" if which == "expr" else "gfags.dat"
        (work / name).write_text("Header Only Line Here\n")
        assert call(["stat", "expr.dat", "gfags.dat", "--nboot", "1000"]) == 1
        assert not (work / "stat.csv").exists()

    def test_rule066_missing_input_file_exit_1_nothing_written(self, work, capsys):
        assert call(["stat", "nope.dat", "gfags.dat", "--nboot", "1000"]) == 1
        assert not (work / "stat.csv").exists()
        cap = capsys.readouterr()
        assert (cap.out + cap.err).strip()

    @pytest.mark.parametrize("expr_body,line", [
        ("p1 G1 1 2\np2 G2 -3 4\n", 2),
        ("p1 G1 1 2\np2 G2 3 4\np3 G3 5 6\np4 G4 7 -0.25\n", 4),
    ])
    def test_rule050_rule066_negative_signal_exit_1_naming_the_line_nothing_written(
            self, work, capsys, expr_body, line):
        # 2026-11-28: default mode rejects negative signals; exit 1, the line is named, the
        # previous report is kept (RULE-067).
        (work / "expr.dat").write_text("ID Gene A B\n" + expr_body)
        (work / "stat.csv").write_text("PREVIOUS RESULTS\n")
        assert call(["stat", "expr.dat", "gfags.dat", "--nboot", "1000"]) == 1
        assert (work / "stat.csv").read_text() == "PREVIOUS RESULTS\n"
        cap = capsys.readouterr()
        assert re.search(rf"line {line}\b", cap.err)
        assert "non-negative" in cap.err

    def test_rule050_q4_compat_v1_still_accepts_negative_signals(self, work):
        # 2026-11-28: v1.0 behaviour unchanged under --compat-v1 (fixture 'negative').
        e, g = synthetic("negative")
        shutil.copy(e, work / "expr.dat")
        shutil.copy(g, work / "gfags.dat")
        assert call(["stat", "expr.dat", "gfags.dat", "--compat-v1", "--nboot", "1000", "--seed", "1"]) == 0
        assert parse_stat(read_text(work / "stat.csv")).cell("A", "H_Alpha") == "  -21.4786"

    def test_rule050_zero_signals_accepted(self, work):
        # 2026-11-28: zeros are allowed (the ranks fixture has Z1 '0 0').
        assert "p6 Z1 0 0" in (work / "expr.dat").read_text()
        assert call(["stat", "expr.dat", "gfags.dat", "--nboot", "1000", "--seed", "1"]) == 0
        assert (work / "stat.csv").is_file()

    def test_rule034_q5_paths_with_slashes_work(self, work):
        # Legacy tokenizer ends the line at '/', so `stat data/expr.dat` cannot be used (RULE-034).
        (work / "data").mkdir()
        shutil.move(work / "expr.dat", work / "data" / "expr.dat")
        assert call(["stat", "data/expr.dat", "gfags.dat", "--nboot", "1000"]) == 0
        assert (work / "stat.csv").is_file()


# ----------------------------------------------------------------------------- seed / compat
class TestSeedAndCompat:
    def test_rule004_q2c_seed_written_and_runs_byte_identical(self, work):
        assert call(["stat", "expr.dat", "gfags.dat", "--seed", "987", "--statfile", "a.csv"]) == 0
        assert call(["stat", "expr.dat", "gfags.dat", "--seed", "987", "--statfile", "b.csv"]) == 0
        a = (work / "a.csv").read_bytes()
        assert a == (work / "b.csv").read_bytes()
        assert "Bootstrap seed:;987" in read_text(work / "a.csv").split("\n")

    def test_rule004_q2c_unseeded_run_records_a_reusable_seed(self, work):
        assert call(["stat", "expr.dat", "gfags.dat", "--statfile", "a.csv", "--nboot", "2000"]) == 0
        line = [l for l in read_text(work / "a.csv").split("\n") if l.startswith("Bootstrap seed:;")]
        assert len(line) == 1
        seed = line[0].split(";", 1)[1]
        assert seed.isdigit()
        assert call(["stat", "expr.dat", "gfags.dat", "--statfile", "b.csv", "--nboot", "2000",
                     "--seed", seed]) == 0
        assert (work / "a.csv").read_bytes() == (work / "b.csv").read_bytes()

    def test_rule002_rule006_q4_compat_v1_flag_prints_legacy_nan_and_zero_p(self, work):
        # Legacy (oracle, fixture 'ranks'): gF row N_Alpha 'NaN', p '0.0000', SIG '*'.
        assert call(["stat", "expr.dat", "gfags.dat", "--compat-v1", "--nboot", "1000", "--seed", "1"]) == 0
        gF = parse_stat(read_text(work / "stat.csv")).row("gF")
        assert gF[9] == "       NaN" and gF[10] == "    0.0000" and gF[14] == "*  "


# ----------------------------------------------------------------------------- duplicates
class TestDuplicateWarning:
    def test_rule053_repeated_rows_warned_on_stderr_and_counted_once(self, work, capsys):
        # 2026-11-28 (RULE-053 reviewed: count once): repeated (group, gene) rows are ignored and
        # listed in a stderr warning; the group key is case-insensitive (Q2h).
        (work / "gfags.dat").write_text("Group Gene\ngA R1\ngB R2\nGA R1\ngB R2\ngD M1\n")
        assert call(["stat", "expr.dat", "gfags.dat", "--nboot", "1000", "--seed", "1"]) == 0
        cap = capsys.readouterr()
        warn = [l for l in cap.err.splitlines() if "repeated" in l]
        assert len(warn) == 1
        assert "2 repeated" in warn[0] and "GA R1" in warn[0] and "gB R2" in warn[0]
        assert warn[0].index("GA R1") < warn[0].index("gB R2")      # file order
        p = parse_stat(read_text(work / "stat.csv"))
        assert p.names() == ["gA", "gB", "gD"]
        assert p.cell("gA", "GENES").strip() == "1.0"
        assert p.footer_value("No. of genes in all GFAGs:") == "      3"

    def test_rule053_no_warning_without_repeats(self, work, capsys):
        assert call(["stat", "expr.dat", "gfags.dat", "--nboot", "1000", "--seed", "1"]) == 0
        assert "repeated" not in capsys.readouterr().err

    def test_rule053_q4_compat_v1_keeps_repeats_without_warning(self, work, capsys):
        # v1.0 behaviour unchanged under --compat-v1: the repeat counts twice, no warning.
        (work / "gfags.dat").write_text("Group Gene\ngA R1\ngA R1\n")
        assert call(["stat", "expr.dat", "gfags.dat", "--compat-v1", "--nboot", "1000", "--seed", "1"]) == 0
        assert "repeated" not in capsys.readouterr().err
        assert parse_stat(read_text(work / "stat.csv")).cell("gA", "GENES").strip() == "2.0"


# ----------------------------------------------------------------------------- report write path
class TestReportWritePath:
    """Architecture review finding 1: an unusable --statfile is refused before any work, and a
    write never leaves a truncated report (RULE-066/067)."""

    def test_rule067_missing_directory_exit_2_before_work(self, work, capsys):
        assert call(["stat", "expr.dat", "gfags.dat", "--statfile", "nodir/out.csv", "--nboot", "1000"]) == 2
        assert "Traceback" not in capsys.readouterr().err

    def test_rule067_directory_as_target_exit_2(self, work):
        (work / "out").mkdir()
        assert call(["stat", "expr.dat", "gfags.dat", "--statfile", "out", "--nboot", "1000"]) == 2

    @pytest.mark.skipif(os.geteuid() == 0, reason="root ignores directory permissions")
    def test_rule067_read_only_directory_exit_2_previous_report_kept(self, work):
        ro = work / "ro"
        ro.mkdir()
        (ro / "stat.csv").write_text("PREVIOUS\n")
        ro.chmod(0o555)
        try:
            assert call(["stat", "expr.dat", "gfags.dat", "--statfile", "ro/stat.csv", "--nboot", "1000"]) == 2
            assert (ro / "stat.csv").read_text() == "PREVIOUS\n"
        finally:
            ro.chmod(0o755)

    def test_rule067_failed_write_exit_1_previous_report_kept_no_temp_left(self, work, monkeypatch):
        (work / "stat.csv").write_text("PREVIOUS\n")
        import viacomplex._cli as shared

        def boom(src, dst):
            raise OSError(28, "No space left on device")
        monkeypatch.setattr(shared.os, "replace", boom)
        assert call(["stat", "expr.dat", "gfags.dat", "--nboot", "1000"]) == 1
        assert (work / "stat.csv").read_text() == "PREVIOUS\n"
        assert not [p for p in work.iterdir() if p.name.endswith(".tmp")]

    def test_rule043_q5_refuses_hard_link_to_input(self, work):
        os.link(work / "expr.dat", work / "hard.csv")
        before = (work / "expr.dat").read_bytes()
        assert call(["stat", "expr.dat", "gfags.dat", "--statfile", "hard.csv", "--nboot", "1000"]) == 2
        assert (work / "expr.dat").read_bytes() == before

    def test_q4_compat_flag_cannot_be_abbreviated(self, work):
        assert call(["stat", "expr.dat", "gfags.dat", "--comp", "--nboot", "1000"]) == 2


# ------------------------------------------------------------------ SEC-011 class (2026-11-28): symlinks
class TestSymlinkedOutputs:
    def test_statfile_that_is_a_symlink_is_refused_and_its_target_kept(self, work, capsys):
        (work / "victim.txt").write_text("PRECIOUS\n")
        os.symlink(work / "victim.txt", work / "stat.csv")      # e.g. planted in a received folder
        assert call(["stat", "expr.dat", "gfags.dat", "--nboot", "1000"]) == 2
        assert (work / "victim.txt").read_text() == "PRECIOUS\n"
        assert "symbolic link" in capsys.readouterr().err

    def test_link_created_after_staging_is_refused_at_commit(self, work):
        from viacomplex._cli import StagedWrite
        (work / "victim.txt").write_text("PRECIOUS\n")
        staged = StagedWrite(work / "out.csv", lambda p: Path(p).write_text("new\n"))
        os.symlink(work / "victim.txt", work / "out.csv")
        with pytest.raises(OSError):
            staged.commit()
        assert (work / "victim.txt").read_text() == "PRECIOUS\n"
        assert not [p for p in work.iterdir() if p.name.endswith(".tmp")]


class TestV2SecurityPass:
    """2026-11-28 security pass on v2 (SECURITY_FINDINGS_V2.md)."""

    def test_v2_007_symlinked_output_directory_is_refused(self, work, capsys):
        (work / "victim").mkdir()
        os.symlink(work / "victim", work / "out")
        assert call(["stat", "expr.dat", "gfags.dat", "--nboot", "1000", "--statfile", "out/stat.csv"]) == 2
        assert not (work / "victim" / "stat.csv").exists()
        assert "linked directory" in capsys.readouterr().err

    def test_v2_007_real_subdirectory_still_works(self, work):
        (work / "res").mkdir()
        assert call(["stat", "expr.dat", "gfags.dat", "--nboot", "1000", "--statfile", "res/stat.csv"]) == 0
        assert (work / "res" / "stat.csv").exists()

    def test_v2_006_fifo_at_statfile_is_refused(self, work, capsys):
        os.mkfifo(work / "stat.csv")
        assert call(["stat", "expr.dat", "gfags.dat", "--nboot", "1000"]) == 2
        assert "FIFO" in capsys.readouterr().err

    def test_v2_008_planted_setuid_and_world_writable_modes_are_not_copied(self, work):
        (work / "stat.csv").write_text("old\n")
        os.chmod(work / "stat.csv", 0o6777)
        old = os.umask(0o077)
        try:
            from importlib import reload
            import viacomplex._cli as c
            c._UMASK = 0o077
            assert call(["stat", "expr.dat", "gfags.dat", "--nboot", "1000"]) == 0
        finally:
            os.umask(old)
            c._UMASK = c._read_umask()
        assert stat.S_IMODE(os.stat(work / "stat.csv").st_mode) == 0o700
