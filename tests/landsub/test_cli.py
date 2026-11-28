"""viacomplex.land_cli.main: `viacomplex-land land <expression> [network] [options]`.

Legacy: ViaComplex_cl.f90:66-80 (dispatch), 257-269 (samp), 359-381 (build), landsub.f90.
  RULE-041 --samples {1,2}, default 1 (v1.0 samp default '1')
  RULE-045 --build {node,edge,edgenode}, default edgenode
  RULE-044/055 --idmode (7 values, default symbol), used only with the built-in model
  RULE-057 Pajek networks are accepted (intended difference)
  RULE-066 an unreadable/malformed input: exit 1, message names file and line, nothing written
  RULE-068 the record log is written only when nodes are missing; names --landfile
  RULE-043/Q5 --points may not resolve to an input file or an .ini file (exit 2)
Exit 2 for any command-line error (argparse exits are tolerated, the code is what matters).
"""

from __future__ import annotations

import csv
import shutil

import pytest

from .conftest import shipped
from .helpers import expr_text, medusa_text, parse_record_ids, read_text, record_heading, write
from viacomplex.land_cli import main

NODES = [("TP53", 0.1, 0.1), ("NOPE1", 0.9, 0.9), ("BRCA1", 0.3, 0.3), ("XPC", 0.7, 0.5)]
EDGES = [("TP53", "BRCA1"), ("BRCA1", "XPC"), ("XPC", "NOPE1"), ("BRCA1", "TP53")]
ROWS = [("p1", "TP53", 10, 20), ("p2", "BRCA1", 30, 40), ("p3", "XPC", 50, 60), ("p4", "XPC", 70, 80)]


def call(argv) -> int:
    try:
        return int(main(argv))
    except SystemExit as exc:   # tolerate argparse-style exits; the code is what matters
        return int(exc.code if isinstance(exc.code, int) else 2)


def read_points(path):
    with open(path, newline="") as fh:
        r = list(csv.reader(fh))
    assert r[0] == ["x", "y", "exp", "ctr", "kind"]
    return [(float(a), float(b), float(c), float(d), k) for a, b, c, d, k in r[1:]]


@pytest.fixture
def work(tmp_path, monkeypatch):
    """cwd = tmp dir with net.dat (NOPE1 unmatched) and expr.dat (4 columns)."""
    write(tmp_path / "net.dat", medusa_text(EDGES, NODES))
    write(tmp_path / "expr.dat", expr_text(ROWS))
    write(tmp_path / "full.dat", expr_text(ROWS + [("p5", "NOPE1", 1, 3)]))
    monkeypatch.chdir(tmp_path)
    return tmp_path


def outputs(d):
    return sorted(p.name for p in d.iterdir() if p.name not in ("net.dat", "expr.dat", "full.dat"))


# ----------------------------------------------------------------------------- success paths
class TestPointsCsv:
    def test_rule041_rule045_defaults_one_sample_edgenode(self, work):
        assert call(["land", "expr.dat", "net.dat", "--points", "p.csv"]) == 0
        pts = read_points(work / "p.csv")
        # samples default 1: exp from column 3, ctr = 1; NOPE1 excluded (Q2i); links B-X then B-T
        assert pts == [
            (0.1, 0.1, 10.0, 1.0, "node"), (0.3, 0.3, 30.0, 1.0, "node"), (0.7, 0.5, 60.0, 1.0, "node"),
            pytest.approx((0.5, 0.4, 45.0, 1.0, "link")), pytest.approx((0.2, 0.2, 20.0, 1.0, "link"))]

    def test_rule041_samples_2_reads_control(self, work):
        assert call(["land", "expr.dat", "net.dat", "--samples", "2", "--build", "node",
                     "--points", "p.csv"]) == 0
        assert [p[2:4] for p in read_points(work / "p.csv")] == [(10.0, 20.0), (30.0, 40.0), (60.0, 70.0)]

    @pytest.mark.parametrize("build,kinds", [("node", ["node"] * 4), ("edge", ["link"] * 3),
                                             ("edgenode", ["node"] * 4 + ["link"] * 3)])
    def test_rule012_rule045_build_option(self, work, build, kinds):
        assert call(["land", "full.dat", "net.dat", "--build", build, "--points", "p.csv"]) == 0
        assert [p[4] for p in read_points(work / "p.csv")] == kinds

    def test_points_csv_numbers_round_trip_exactly(self, work):
        # repr-level precision: the CSV values equal landscape_points' float64 values
        from viacomplex.io import read_expression
        from viacomplex.land import landscape_points
        from viacomplex.network import read_network
        write(work / "odd.dat", expr_text([("p1", "TP53", 1, 3), ("p2", "TP53", 1, 4), ("p3", "BRCA1", 0.1, 0.7),
                                           ("p4", "XPC", 2, 9), ("p5", "NOPE1", 1e-7, 123456.789)]))
        assert call(["land", "odd.dat", "net.dat", "--samples", "2", "--points", "p.csv"]) == 0
        net = read_network(work / "net.dat")
        lp = landscape_points(net, net.nodes, read_expression(work / "odd.dat", samples=2), samples=2)
        got = read_points(work / "p.csv")
        want = [(float(c[0]), float(c[1]), float(e), float(r)) for c, e, r in zip(lp.coords, lp.exp, lp.ctr)]
        assert [g[:4] for g in got] == want     # exact, not approximate
        assert [g[4] for g in got] == list(lp.kind)

    def test_rule057_pajek_network_accepted(self, work):
        write(work / "net.net", '*Vertices 2\n1 "TP53" 0.1 0.1\n2 "BRCA1" 0.3 0.3\n*Edges\n1 2\n')
        assert call(["land", "expr.dat", "net.net", "--points", "p.csv"]) == 0
        assert len(read_points(work / "p.csv")) == 3

    def test_rule055_builtin_model_with_shipped_expression(self, work):
        shutil.copy(shipped("expression_a_b.dat"), work / "ab.dat")
        assert call(["land", "ab.dat", "--samples", "2", "--build", "node", "--points", "p.csv"]) == 0
        pts = read_points(work / "p.csv")
        assert len(pts) == 180
        # node 1 = AIFM1 at (0.5381, 0.6085); baseline land_gm_samp2_node row 1: 159.293, 172.417
        assert pts[0][:4] == pytest.approx((0.5381, 0.6085, 159.293, 172.417), rel=1e-6)
        assert not (work / "file_rec.log").exists()       # every symbol matches

    def test_rule055_idmode_ignored_with_a_user_network(self, work):
        assert call(["land", "full.dat", "net.dat", "--idmode", "entrez", "--points", "a.csv"]) == 0
        assert call(["land", "full.dat", "net.dat", "--points", "b.csv"]) == 0
        assert (work / "a.csv").read_bytes() == (work / "b.csv").read_bytes()

    def test_rule044_idmode_selects_codes_column_with_builtin_model(self, work, capsys):
        shutil.copy(shipped("expression_a_b.dat"), work / "ab.dat")
        # The expression is keyed by symbols: no entrez ID matches. Default mode (Q2i) leaves no
        # point, so there is nothing to draw: exit 1 with a hint, nothing written (D-34).
        assert call(["land", "ab.dat", "--idmode", "entrez", "--points", "p.csv",
                     "--record-log", "rec.log"]) == 1
        assert "--idmode" in capsys.readouterr().err
        assert not (work / "p.csv").exists() and not (work / "rec.log").exists()
        # --compat-v1 keeps the unmatched nodes at zero, so the run completes and logs all 180
        assert call(["land", "ab.dat", "--idmode", "entrez", "--points", "p.csv",
                     "--record-log", "rec.log", "--compat-v1"]) == 0
        text = read_text(work / "rec.log")
        assert record_heading(text) == "entrez(s) not found:"
        ids = parse_record_ids(text)
        assert len(ids) == 180 and ids[0] == "9131" and ids[-1] == "2547"

    def test_q4_hidden_compat_v1_keeps_unmatched_nodes(self, work):
        assert call(["land", "expr.dat", "net.dat", "--samples", "2", "--build", "node",
                     "--compat-v1", "--points", "p.csv"]) == 0
        pts = read_points(work / "p.csv")
        assert len(pts) == 4 and pts[1] == (0.9, 0.9, 0.0, 0.0, "node")

    def test_success_overwrites_an_existing_points_file(self, work):
        (work / "p.csv").write_text("old\n")
        assert call(["land", "expr.dat", "net.dat", "--points", "p.csv"]) == 0
        assert len(read_points(work / "p.csv")) == 5


class TestRecordLog:
    def test_rule068_written_when_nodes_missing_user_network(self, work):
        assert call(["land", "expr.dat", "net.dat", "--points", "p.csv"]) == 0
        text = read_text(work / "file_rec.log")
        assert record_heading(text) == "Node(s) not found:"
        assert parse_record_ids(text) == ["NOPE1"]
        assert "plot.pdf" in text

    def test_rule068_not_written_when_every_node_matches(self, work):
        assert call(["land", "full.dat", "net.dat", "--points", "p.csv"]) == 0
        assert not (work / "file_rec.log").exists()

    def test_rule068_record_log_and_landfile_options(self, work):
        assert call(["land", "expr.dat", "net.dat", "--points", "p.csv", "--record-log", "miss.log",
                     "--landfile", "figure.pdf"]) == 0
        assert not (work / "file_rec.log").exists()
        text = read_text(work / "miss.log")
        assert "figure.pdf" in text and parse_record_ids(text) == ["NOPE1"]

    def test_rule068_builtin_model_heading_uses_idmode(self, work):
        write(work / "few.dat", expr_text([("p1", "AIFM1", 1, 2), ("p2", "AKT1", 3, 4)]))
        assert call(["land", "few.dat", "--points", "p.csv"]) == 0
        text = read_text(work / "file_rec.log")
        assert record_heading(text) == "symbol(s) not found:"
        ids = parse_record_ids(text)
        assert len(ids) == 178 and "AIFM1" not in ids and "AKT1" not in ids
        assert ids[0] == "AKT2"           # node order: node 3 is the first unmatched
        assert len(read_points(work / "p.csv")) >= 2


# ----------------------------------------------------------------------------- input errors
class TestInputErrors:
    def _assert_nothing_written(self, work):
        assert outputs(work) == []

    def test_rule066_missing_expression_exit_1_nothing_written(self, work, capsys):
        assert call(["land", "nope.dat", "net.dat", "--points", "p.csv"]) == 1
        assert "nope.dat" in capsys.readouterr().err
        self._assert_nothing_written(work)

    def test_rule066_missing_network_exit_1_nothing_written(self, work, capsys):
        assert call(["land", "expr.dat", "nonet.dat", "--points", "p.csv"]) == 1
        assert "nonet.dat" in capsys.readouterr().err
        self._assert_nothing_written(work)

    def test_rule061_rule066_malformed_network_names_file_and_line(self, work, capsys):
        write(work / "bad.dat", "*edges\nTP53 BRCA1\nBRCA1 FOO\n*nodes\nTP53 0 0\nBRCA1 1 1\n")
        assert call(["land", "expr.dat", "bad.dat", "--points", "p.csv"]) == 1
        err = capsys.readouterr().err
        assert "bad.dat" in err and "3" in err
        assert outputs(work) == ["bad.dat"]

    def test_rule060_rule066_malformed_pajek_names_file_and_line(self, work, capsys):
        write(work / "bad.net", '*Vertices 2\n1 "TP53" 0 0\n2 "BRCA1" x 1\n*Edges\n1 2\n')
        assert call(["land", "expr.dat", "bad.net", "--points", "p.csv"]) == 1
        err = capsys.readouterr().err
        assert "bad.net" in err and "3" in err
        assert outputs(work) == ["bad.net"]

    def test_rule057_unknown_network_format_exit_1(self, work):
        write(work / "bad.txt", "hello\nTP53 BRCA1\n")
        assert call(["land", "expr.dat", "bad.txt", "--points", "p.csv"]) == 1
        assert outputs(work) == ["bad.txt"]

    def test_rule054_rule066_two_samples_on_three_column_file_names_file_and_line(self, work, capsys):
        write(work / "a.dat", expr_text([r[:3] for r in ROWS], header="ID Gene A"))
        assert call(["land", "a.dat", "net.dat", "--samples", "2", "--points", "p.csv"]) == 1
        err = capsys.readouterr().err
        assert "a.dat" in err and "1" in err
        assert outputs(work) == ["a.dat"]

    def test_rule054_one_sample_on_three_column_file_is_fine(self, work):
        write(work / "a.dat", expr_text([r[:3] for r in ROWS], header="ID Gene A"))
        assert call(["land", "a.dat", "net.dat", "--points", "p.csv"]) == 0

    def test_rule066_non_numeric_signal_exit_1(self, work, capsys):
        write(work / "e.dat", expr_text([("p1", "TP53", 1, 2), ("p2", "XPC", "abc", 3)]))
        assert call(["land", "e.dat", "net.dat", "--samples", "2", "--points", "p.csv"]) == 1
        err = capsys.readouterr().err
        assert "e.dat" in err and "2" in err
        assert outputs(work) == ["e.dat"]

    def test_rule066_error_leaves_existing_points_file_untouched(self, work):
        (work / "p.csv").write_text("previous\n")
        assert call(["land", "nope.dat", "net.dat", "--points", "p.csv"]) == 1
        assert (work / "p.csv").read_text() == "previous\n"
        assert not (work / "file_rec.log").exists()

    def test_rule066_duplicate_node_name_exit_1(self, work):
        write(work / "dup.dat", "*edges\nTP53 XPC\n*nodes\nTP53 0 0\nXPC 1 1\nTP53 2 2\n")
        assert call(["land", "expr.dat", "dup.dat", "--points", "p.csv"]) == 1
        assert outputs(work) == ["dup.dat"]


# ----------------------------------------------------------------------------- usage errors
class TestUsageErrors:
    @pytest.mark.parametrize("value", ["0", "3", "two", ""])
    def test_rule041_samples_must_be_1_or_2(self, work, value):
        assert call(["land", "expr.dat", "net.dat", "--samples", value, "--points", "p.csv"]) == 2
        assert outputs(work) == []

    @pytest.mark.parametrize("value", ["nodes", "Edge", "all", ""])
    def test_rule045_build_values(self, work, value):
        assert call(["land", "expr.dat", "net.dat", "--build", value, "--points", "p.csv"]) == 2
        assert outputs(work) == []

    @pytest.mark.parametrize("value", ["Symbol", "gene", "ensembl", ""])
    def test_rule044_idmode_values_case_sensitive(self, work, value):
        assert call(["land", "expr.dat", "--idmode", value, "--points", "p.csv"]) == 2
        assert outputs(work) == []

    @pytest.mark.parametrize("value", ["symbol", "entrez", "refseq", "uniprot", "emblgene",
                                       "emblpeptide", "unigene"])
    def test_rule044_every_idmode_is_accepted(self, work, value):
        assert call(["land", "full.dat", "net.dat", "--idmode", value, "--points", "p.csv"]) == 0

    def test_points_is_optional_the_figure_is_always_drawn(self, work):
        # Phase 3: v1.0 always drew the landscape (default plot.pdf); --points is an extra output
        assert call(["land", "expr.dat", "net.dat"]) == 0
        assert "plot.pdf" in outputs(work) and "p.csv" not in outputs(work)

    def test_missing_expression_argument(self, work):
        assert call(["land", "--points", "p.csv"]) == 2

    def test_unknown_subcommand_and_no_subcommand(self, work):
        assert call(["stat", "expr.dat", "--points", "p.csv"]) == 2
        assert call([]) == 2

    def test_too_many_positionals(self, work):
        assert call(["land", "expr.dat", "net.dat", "extra.dat", "--points", "p.csv"]) == 2

    @pytest.mark.parametrize("target", ["expr.dat", "net.dat", "./expr.dat"])
    def test_rule043_points_may_not_be_an_input_file(self, work, target):
        before = (work / target).read_bytes()
        assert call(["land", "expr.dat", "net.dat", "--points", target]) == 2
        assert (work / target).read_bytes() == before
        assert outputs(work) == []

    def test_rule043_points_may_not_be_the_input_through_another_path(self, work):
        (work / "sub").mkdir()
        assert call(["land", "expr.dat", "net.dat", "--points", "sub/../expr.dat"]) == 2

    @pytest.mark.parametrize("target", ["netmod.ini", "codes.ini", "out.INI", "x.ini"])
    def test_rule043_points_may_not_be_an_ini_file(self, work, target):
        assert call(["land", "expr.dat", "net.dat", "--points", target]) == 2
        assert not (work / target).exists()
