"""Regressions for the Phase 2 architecture review (TRANSFORMATION_NOTES.md, Architecture review)."""
from __future__ import annotations

import os

import numpy as np
import pytest

from viacomplex.io import read_expression
from viacomplex.land import ModelError, landscape_points, load_model, write_record_log
from viacomplex.land_cli import main
from viacomplex.network import NetworkFormatError, read_network

MEDUSA = "*edges\nA B\nB C\n*nodes\nA 0 0\nB 1 0\nC 1 1\n"
HEADER = "ORD_NETWORK\tGene_Symbol\tEntrez_Gene_ID\tRefSeq\tUniProt_ID\tEnsembl_Gene_ID\tEnsembl_Peptide_ID\tUniGene_ID"


def _w(p, text, enc="latin-1"):
    p.write_bytes(text.encode(enc) if isinstance(text, str) else text)
    return p


@pytest.fixture
def work(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    _w(tmp_path / "net.dat", MEDUSA)
    _w(tmp_path / "expr.dat", "ID Gene X Y\np1 A 1 2\np2 B 3 4\n")   # C has no data
    return tmp_path


# ------------------------------------------------------------------ RULE-066: outputs stay consistent
def test_rule066_failed_log_write_leaves_previous_points(work, monkeypatch):
    _w(work / "p.csv", "PREVIOUS\n")
    import viacomplex.land_cli as cli

    def boom(*a, **k):
        raise OSError(28, "No space left on device")
    monkeypatch.setattr(cli, "write_record_log", boom)
    assert main(["land", "expr.dat", "net.dat", "--samples", "2", "--points", "p.csv"]) == 1
    assert (work / "p.csv").read_text() == "PREVIOUS\n"
    assert not (work / "file_rec.log").exists()
    assert not [p for p in work.iterdir() if p.name.endswith(".tmp")]


def test_rule068_stale_log_removed_after_a_clean_run(work):
    assert main(["land", "expr.dat", "net.dat", "--samples", "2", "--points", "p.csv"]) == 0
    assert (work / "file_rec.log").exists()                   # C missing
    _w(work / "expr.dat", "ID Gene X Y\np1 A 1 2\np2 B 3 4\np3 C 5 6\n")
    assert main(["land", "expr.dat", "net.dat", "--samples", "2", "--points", "p.csv"]) == 0
    assert not (work / "file_rec.log").exists()               # would describe the earlier data


@pytest.mark.skipif(os.geteuid() == 0, reason="root ignores directory permissions")
def test_record_log_directory_only_needed_when_a_log_is_written(work, tmp_path_factory):
    out = tmp_path_factory.mktemp("out")
    _w(work / "expr.dat", "ID Gene X Y\np1 A 1 2\np2 B 3 4\np3 C 5 6\n")   # all match
    work.chmod(0o555)
    try:
        assert main(["land", "expr.dat", "net.dat", "--samples", "2", "--points", str(out / "p.csv"),
                     "--landfile", str(out / "plot.pdf")]) == 0
    finally:
        work.chmod(0o755)


def test_existing_output_keeps_its_permissions(work):
    _w(work / "p.csv", "old\n")
    (work / "p.csv").chmod(0o600)
    assert main(["land", "expr.dat", "net.dat", "--samples", "2", "--points", "p.csv"]) == 0
    assert (work / "p.csv").stat().st_mode & 0o777 == 0o600


def test_help_returns_zero():
    assert main(["land", "--help"]) == 0


# ------------------------------------------------------------------ network parsing
def test_fortran_d_exponent_coordinates_accepted(tmp_path):
    n = read_network(_w(tmp_path / "n.dat", "*edges\nA B\n*nodes\nA 0.5D+00 1d0\nB 1 0\n"))
    assert n.coords.tolist() == [[0.5, 1.0], [1.0, 0.0]]


@pytest.mark.parametrize("text", [
    "*edges\nA B\n*nodes\nA 1_000 0\nB 1 0\n",                       # Python-only number form
    "*Vertices 2\n1_0 \"A\" 0 0\n2 \"B\" 1 1\n*Edges\n1 2\n",           # Python-only int form
    "*Vertices 2\n1 \"A 0 0\n2 \"B\" 1 1\n*Edges\n1 2\n",               # unterminated quote
])
def test_malformed_tokens_rejected(tmp_path, text):
    with pytest.raises(NetworkFormatError):
        read_network(_w(tmp_path / "n.dat", text))


@pytest.mark.parametrize("bom", [b"\xef\xbb\xbf"])
def test_byte_order_mark_ignored(tmp_path, bom):
    n = read_network(_w(tmp_path / "n.dat", bom + MEDUSA.encode()))
    assert n.nodes == ("A", "B", "C")


def test_network_and_points_compare_by_identity_and_are_hashable(tmp_path):
    a = read_network(_w(tmp_path / "n.dat", MEDUSA))
    b = read_network(tmp_path / "n.dat")
    assert a == a and a != b and isinstance(hash(a), int)


def test_landscape_point_arrays_are_read_only(work):
    net = read_network(work / "net.dat")
    pts = landscape_points(net, net.nodes, read_expression(work / "expr.dat"))
    for arr in (pts.coords, pts.exp, pts.ctr):
        with pytest.raises(ValueError):
            arr[0] = 1
    assert pts.n_nodes == 2 and len(pts) - pts.n_nodes == 1


# ------------------------------------------------------------------ Q2j: codes table validated
def _model(tmp_path, rows, header=HEADER):
    _w(tmp_path / "net.dat", "*edges\n1 2\n*nodes\n1 0 0\n2 1 1\n")
    _w(tmp_path / "codes.ini", header + "\n" + "\n".join(rows) + "\n")
    return tmp_path / "net.dat", tmp_path / "codes.ini"


@pytest.mark.parametrize("rows,header", [
    (["1\tA\t\t11\tP1\tE1\tEP1\tH1", "2\tB\t22\tR2\tP2\tE2\tEP2\tH2"], HEADER),   # empty entrez cell
    (["1\tA\t11\tR1\tP1\tE1\tEP1", "2\tB\t22\tR2\tP2\tE2\tEP2\tH2"], HEADER),      # short row
    (["1\tA\t11\tR1\tP1\tE1\tEP1\tH1", "2\tB\t22\tR2\tP2\tE2\tEP2\tH2"],
     HEADER.replace("ORD_NETWORK", "ORD")),                                         # wrong key column
])
def test_codes_table_cannot_shift_columns_silently(tmp_path, rows, header):
    net, codes = _model(tmp_path, rows, header)
    with pytest.raises(ModelError):
        load_model(net, codes, "entrez")


# ------------------------------------------------------------------ record log
def test_record_log_wording_follows_mode_and_keeps_latin1_bytes(tmp_path):
    p = tmp_path / "rec.log"
    write_record_log(p, ["G\xe9ne1"], idmode=None, landfile="plot.pdf", excluded=False, points_file="p.csv")
    raw = p.read_bytes()
    assert b"G\xe9ne1" in raw                       # same bytes as in the input file
    text = raw.decode("latin-1")
    assert "kept in the landscape with zero signal" in text and "left out" not in text
    assert "Landscape points written to: p.csv" in text


# ------------------------------------------------------------------ Phase 4 review H1 / M1
def test_h1_clean_run_never_deletes_a_foreign_file_at_record_log(work, capsys):
    _w(work / "expr.dat", "ID Gene X Y\np1 A 1 2\np2 B 3 4\np3 C 5 6\n")   # every node matches
    _w(work / "notes.txt", "my thesis notes\n")
    assert main(["land", "expr.dat", "net.dat", "--samples", "2", "--record-log", "notes.txt"]) == 0
    assert (work / "notes.txt").read_text() == "my thesis notes\n"
    assert "not a ViaComplex record log" in capsys.readouterr().err


def test_h1_own_stale_log_is_removed_with_a_note(work, capsys):
    assert main(["land", "expr.dat", "net.dat", "--samples", "2"]) == 0        # C missing: log written
    assert (work / "file_rec.log").exists()
    _w(work / "expr.dat", "ID Gene X Y\np1 A 1 2\np2 B 3 4\np3 C 5 6\n")
    capsys.readouterr()
    assert main(["land", "expr.dat", "net.dat", "--samples", "2"]) == 0
    assert not (work / "file_rec.log").exists()
    assert "removed the record log of an earlier run" in capsys.readouterr().err


def test_h1_v1_record_log_counts_as_ours(work):
    _w(work / "file_rec.log", " ViaComplex v.1.0 (BETA)\n \n This is a record file\n")
    _w(work / "expr.dat", "ID Gene X Y\np1 A 1 2\np2 B 3 4\np3 C 5 6\n")
    assert main(["land", "expr.dat", "net.dat", "--samples", "2"]) == 0
    assert not (work / "file_rec.log").exists()


@pytest.mark.parametrize("target", ["sub", "nodir/rec.log"])
def test_m1_unusable_record_log_is_a_usage_error_before_any_work(work, target):
    (work / "sub").mkdir()
    assert main(["land", "expr.dat", "net.dat", "--samples", "2", "--record-log", target]) == 2
    assert not (work / "plot.pdf").exists()


# ------------------------------------------------------------------ 2026-11-28: negative signals
def test_negative_signal_is_rejected_with_its_line(work, capsys):
    _w(work / "expr.dat", "ID Gene X Y\np1 A 1 2\np2 B -3 4\n")
    assert main(["land", "expr.dat", "net.dat", "--samples", "2"]) == 1
    err = capsys.readouterr().err
    assert "non-negative" in err and "line 2" in err
    assert not (work / "plot.pdf").exists()


def test_zero_signals_are_allowed_and_compat_still_reads_negatives(work):
    _w(work / "expr.dat", "ID Gene X Y\np1 A 0 2\np2 B 3 0\np3 C 1 1\n")
    assert main(["land", "expr.dat", "net.dat", "--samples", "2"]) == 0
    _w(work / "expr.dat", "ID Gene X Y\np1 A 1 2\np2 B -3 4\np3 C 1 1\n")
    assert main(["land", "expr.dat", "net.dat", "--samples", "2", "--compat-v1", "--landfile", "v1.pdf"]) == 0


def test_landscape_points_api_rejects_negative_signals(work):
    net = read_network(work / "net.dat")
    _w(work / "neg.dat", "ID Gene X Y\np1 A 1 2\np2 B -3 4\n")
    with pytest.raises(ValueError, match="non-negative"):
        landscape_points(net, net.nodes, read_expression(work / "neg.dat"))


# ------------------------------------------------------------------ SEC-011 class (2026-11-28): symlinks
@pytest.mark.parametrize("option,name", [("--landfile", "plot.pdf"), ("--points", "p.csv"),
                                          ("--record-log", "file_rec.log")])
def test_sec011_output_that_is_a_symlink_is_refused(work, option, name, capsys):
    _w(work / "victim.txt", "PRECIOUS\n")
    os.symlink(work / "victim.txt", work / name)
    assert main(["land", "expr.dat", "net.dat", "--samples", "2", option, name]) == 2
    assert (work / "victim.txt").read_text() == "PRECIOUS\n"
    assert "symbolic link" in capsys.readouterr().err


# ------------------------------------------------------------------ v2 security pass (2026-11-28)
def test_v2_006_fifo_at_record_log_never_blocks(work):
    import signal
    os.mkfifo(work / "file_rec.log")
    signal.alarm(20)        # the old code blocked forever on open()
    try:
        code = main(["land", "expr.dat", "net.dat", "--samples", "2"])
    finally:
        signal.alarm(0)
    assert code == 2


def test_v2_006_is_record_log_on_fifo_returns_false(tmp_path):
    from viacomplex.land import is_record_log
    os.mkfifo(tmp_path / "f")
    assert is_record_log(tmp_path / "f") is False


def test_v2_004_control_characters_in_network_names_are_rejected(work, capsys):
    _w(work / "bad.dat", "*edges\nA\x1b[2J B\n*nodes\nA\x1b[2J 0.1 0.2\nB 0.3 0.4\n")
    assert main(["land", "expr.dat", "bad.dat", "--samples", "2"]) == 1
    assert "control characters" in capsys.readouterr().err


def test_v2_007_symlinked_landfile_directory_is_refused(work):
    (work / "victim").mkdir()
    os.symlink(work / "victim", work / "out")
    assert main(["land", "expr.dat", "net.dat", "--samples", "2", "--landfile", "out/plot.pdf"]) == 2
    assert list((work / "victim").iterdir()) == []
