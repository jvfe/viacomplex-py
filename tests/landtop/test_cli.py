"""viacomplex.landtop_cli.main: `viacomplex-landtop [network] --points out.csv`.

Legacy: ViaComplex_cl.f90:81-87 (`landtop gmmodel` -> the built-in netmod.ini), landtop.f90.
  RULE-029 the CSV holds overlap_points: header x,y,to,i,j, repr precision, one row per point
  RULE-058 Medusa and Pajek networks, any tag capitalisation (D-05)
  RULE-066 an unreadable/malformed network: exit 1, message names file and line, nothing written
  RULE-043/Q5 --points may not resolve to the input network or to an .ini file (exit 2)
Exit 2 for any command-line error (argparse exits are tolerated, the code is what matters).
v1.0 printed " Expecting parameter" for a bare `landtop`; the new CLI uses the built-in model.
"""

from __future__ import annotations

import csv

import pytest

from .conftest import shipped
from .helpers import medusa_text, pajek_text, write
from viacomplex.land import load_builtin_model
from viacomplex.landtop_cli import main
from viacomplex.network import read_network
from viacomplex.topology import overlap_points

NODES = [("A", 0.2, 0.2), ("B", 0.6, 0.2), ("C", 0.4, 0.6), ("D", 0.1, 0.5)]
EDGES = [("A", "B"), ("B", "C"), ("C", "A"), ("A", "D")]
INPUTS = ("net.dat", "net.net", "bad.dat")


def call(argv) -> int:
    try:
        return int(main(argv))
    except SystemExit as exc:   # tolerate argparse-style exits; the code is what matters
        return int(exc.code if isinstance(exc.code, int) else 2)


def read_csv(path):
    with open(path, newline="") as fh:
        rows = list(csv.reader(fh))
    assert rows[0] == ["x", "y", "to", "i", "j"]
    return [(float(x), float(y), float(t), int(i), int(j)) for x, y, t, i, j in rows[1:]]


def expected_rows(net):
    op = overlap_points(net)
    return [(float(c[0]), float(c[1]), float(v), int(p[0]), int(p[1]))
            for c, v, p in zip(op.coords, op.value, op.pairs)]


@pytest.fixture
def work(tmp_path, monkeypatch):
    write(tmp_path / "net.dat", medusa_text(EDGES, NODES))
    write(tmp_path / "net.net", pajek_text(NODES, [(1, 2), (2, 3), (3, 1), (1, 4)]))
    write(tmp_path / "bad.dat", "*edges\nA B\n*nodes\nA 0.1 0.2\nB 0.3 oops\n")
    monkeypatch.chdir(tmp_path)
    return tmp_path


def outputs(d):
    return sorted(p.name for p in d.iterdir() if p.name not in INPUTS)


# ----------------------------------------------------------------------------- success paths
class TestPointsCsv:
    def test_rule029_csv_rows_for_triangle_with_pendant(self, work):
        assert call(["net.dat", "--points", "p.csv"]) == 0
        rows = read_csv(work / "p.csv")
        # Brief Q5 (RULE-029 fixed): each pair once, i < j. v1.0 wrote all 12 ordered pairs.
        assert [r[3:] for r in rows] == [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
        assert rows[4][:3] == pytest.approx((0.35, 0.35, 0.5))     # (B, D): shared A, 1/(1+1)
        assert rows[0][:3] == pytest.approx((0.4, 0.2, 1.0))       # (A, B): linked, 1 shared, 2/2

    def test_rule029_csv_equals_overlap_points_exactly(self, work):
        # repr precision: the CSV numbers round-trip to overlap_points' float64 values
        write(work / "odd.dat", medusa_text(EDGES + [("D", "B")],
                                            [("A", 0.123456789, 1e-7), ("B", 1 / 3, 2 / 3),
                                             ("C", 299.1, 239.82), ("D", 0.7, 0.1)]))
        assert call(["odd.dat", "--points", "p.csv"]) == 0
        assert read_csv(work / "p.csv") == expected_rows(read_network(work / "odd.dat"))

    def test_rule058_pajek_network_gives_the_same_csv_as_medusa(self, work):
        assert call(["net.net", "--points", "a.csv"]) == 0
        assert call(["net.dat", "--points", "b.csv"]) == 0
        assert read_csv(work / "a.csv") == read_csv(work / "b.csv")

    def test_rule058_upper_case_medusa_tag_accepted(self, work):
        write(work / "up.dat", medusa_text(EDGES, NODES, head="*EDGES"))
        assert call(["up.dat", "--points", "p.csv"]) == 0
        assert len(read_csv(work / "p.csv")) == 6   # Q5: 6 pairs once (v1.0: 12)

    def test_rule029_shipped_stab_network_net(self, work):
        net = shipped("stab_network.net")
        assert call([str(net), "--points", "p.csv"]) == 0
        assert read_csv(work / "p.csv") == expected_rows(read_network(net))

    def test_rule010_rule029_self_loops_only_has_nothing_to_draw(self, work):
        # v1.0 handed 0 points to the plotter; Phase 3 refuses an empty landscape (D-34): exit 1,
        # nothing written
        write(work / "loops.dat", medusa_text([("A", "A")], NODES[:2]))
        assert call(["loops.dat", "--points", "p.csv"]) == 1
        assert not (work / "p.csv").exists() and not (work / "plot.pdf").exists()

    def test_success_writes_the_points_file_and_the_figure_only(self, work):
        assert call(["net.dat", "--points", "p.csv"]) == 0
        assert outputs(work) == ["p.csv", "plot.pdf"]

    def test_success_overwrites_an_existing_points_file(self, work):
        (work / "p.csv").write_text("old\n")
        assert call(["net.dat", "--points", "p.csv"]) == 0
        assert len(read_csv(work / "p.csv")) == 6   # Q5: 6 pairs once (v1.0: 12)

    def test_points_path_in_a_subdirectory(self, work):
        (work / "out").mkdir()
        assert call(["net.dat", "--points", "out/p.csv"]) == 0
        assert len(read_csv(work / "out" / "p.csv")) == 6


class TestBuiltinModel:
    def test_gmmodel_word_selects_the_builtin_model(self, work):
        assert call(["gmmodel", "--points", "p.csv"]) == 0
        rows = read_csv(work / "p.csv")
        assert len(rows) == 4575   # Q5: 4575 pairs once (v1.0: 9150 ordered)
        # baseline landtop_gm/points.dat row 1: 5.18299997E-01 5.04099965E-01 5.00000000E-01
        assert rows[0][:3] == pytest.approx((0.5183, 0.5041, 0.5), rel=1e-6)
        assert rows == expected_rows(load_builtin_model("symbol")[0])

    def test_omitted_network_selects_the_builtin_model(self, work):
        # v1.0 printed " Expecting parameter" here (pinned live in test_oracle_live.py)
        assert call(["--points", "a.csv"]) == 0
        assert call(["gmmodel", "--points", "b.csv"]) == 0
        assert (work / "a.csv").read_bytes() == (work / "b.csv").read_bytes()

    def test_gmmodel_word_wins_over_a_file_named_gmmodel(self, work):
        # ViaComplex_cl.f90:82 replaces the literal word before any file is opened
        write(work / "gmmodel", medusa_text(EDGES, NODES))
        assert call(["gmmodel", "--points", "p.csv"]) == 0
        assert len(read_csv(work / "p.csv")) == 4575


# ----------------------------------------------------------------------------- input errors
class TestInputErrors:
    def test_rule066_missing_network_exit_1_nothing_written(self, work, capsys):
        assert call(["nope.dat", "--points", "p.csv"]) == 1
        assert "nope.dat" in capsys.readouterr().err
        assert outputs(work) == []

    def test_rule066_malformed_network_names_file_and_line(self, work, capsys):
        assert call(["bad.dat", "--points", "p.csv"]) == 1
        err = capsys.readouterr().err
        assert "bad.dat" in err and "line 5" in err
        assert outputs(work) == []

    def test_rule061_undeclared_endpoint_exit_1_names_the_line(self, work, capsys):
        write(work / "bad.dat", medusa_text([("A", "B"), ("A", "FOO")], NODES))
        assert call(["bad.dat", "--points", "p.csv"]) == 1
        err = capsys.readouterr().err
        assert "bad.dat" in err and "line 3" in err
        assert outputs(work) == []

    def test_rule058_unknown_format_tag_exit_1(self, work, capsys):
        write(work / "bad.dat", "*network\nA B\n")
        assert call(["bad.dat", "--points", "p.csv"]) == 1
        assert "bad.dat" in capsys.readouterr().err
        assert outputs(work) == []

    def test_rule066_error_leaves_an_existing_points_file_untouched(self, work):
        (work / "p.csv").write_text("old\n")
        assert call(["bad.dat", "--points", "p.csv"]) == 1
        assert (work / "p.csv").read_text() == "old\n"
        assert outputs(work) == ["p.csv"]

    def test_rule066_directory_as_network_exit_1(self, work):
        (work / "d").mkdir()
        assert call(["d", "--points", "p.csv"]) == 1
        assert not (work / "p.csv").exists()


# ----------------------------------------------------------------------------- usage errors
class TestUsageErrors:
    def test_points_is_optional_the_figure_is_always_drawn(self, work):
        assert call(["net.dat"]) == 0
        assert outputs(work) == ["plot.pdf"]

    def test_unknown_option(self, work):
        assert call(["net.dat", "--points", "p.csv", "--build", "edge"]) == 2
        assert outputs(work) == []

    def test_two_networks(self, work):
        assert call(["net.dat", "net.net", "--points", "p.csv"]) == 2
        assert outputs(work) == []

    def test_rule043_points_may_not_be_the_input_network(self, work):
        before = (work / "net.dat").read_bytes()
        assert call(["net.dat", "--points", "net.dat"]) == 2
        assert call(["net.dat", "--points", "./sub/../net.dat"]) == 2
        assert (work / "net.dat").read_bytes() == before

    @pytest.mark.parametrize("target", ["netmod.ini", "out.ini", "OUT.INI", "codes.ini"])
    def test_rule043_points_may_not_be_an_ini_file(self, work, target):
        assert call(["net.dat", "--points", target]) == 2
        assert outputs(work) == []

    def test_rule043_points_may_not_be_an_ini_file_with_builtin_model(self, work):
        assert call(["--points", "netmod.ini"]) == 2
        assert call(["gmmodel", "--points", "netmod.ini"]) == 2
        assert outputs(work) == []

    def test_points_directory_must_exist(self, work):
        assert call(["net.dat", "--points", "missing/p.csv"]) == 2
        assert outputs(work) == []

    def test_usage_error_wins_over_a_bad_network(self, work):
        # the command line is checked before the network is read
        assert call(["nope.dat", "--points", "missing/p.csv"]) == 2
