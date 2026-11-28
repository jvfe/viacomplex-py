"""viacomplex.network.read_network on edge tables (new in v2; no v1.0 counterpart).

One link per row: gene_a gene_b gene_a_x gene_a_y gene_b_x gene_b_y. With a header row the columns
are found by name (any case, any order, extra columns ignored); without one the first six columns are
positional. Lines starting with # are comments. A node must have one position on every row.
"""

from __future__ import annotations

import numpy as np
import pytest

from .conftest import shipped
from .helpers import write
from viacomplex.io import read_expression
from viacomplex.land import landscape_points
from viacomplex.main import main
from viacomplex.network import TABLE_COLUMNS, NetworkFormatError, read_network, table_text

HEADER = "gene_a\tgene_b\tgene_a_x\tgene_a_y\tgene_b_x\tgene_b_y\n"
ROWS = "A\tB\t0.1\t0.2\t0.3\t0.5\nB\tC\t0.3\t0.5\t0.7\t0.9\nC\tA\t0.7\t0.9\t0.1\t0.2\n"


def net_of(tmp_path, text: str, name: str = "edges.tsv"):
    return read_network(write(tmp_path / name, text))


def error_of(tmp_path, text: str) -> NetworkFormatError:
    with pytest.raises(NetworkFormatError) as ei:
        net_of(tmp_path, text)
    return ei.value


def named_links(net):
    return [(net.nodes[a], net.nodes[b]) for a, b in net.links]


class TestReading:
    def test_header_by_name(self, tmp_path):
        net = net_of(tmp_path, HEADER + ROWS)
        assert net.format == "table"
        assert net.nodes == ("A", "B", "C")
        assert net.coords.tolist() == [[0.1, 0.2], [0.3, 0.5], [0.7, 0.9]]
        assert named_links(net) == [("A", "B"), ("B", "C"), ("C", "A")]

    def test_no_header_is_positional(self, tmp_path):
        assert net_of(tmp_path, ROWS).coords.tolist() == net_of(tmp_path, HEADER + ROWS, "h.tsv").coords.tolist()

    def test_header_any_order_any_case_extra_columns_ignored(self, tmp_path):
        text = ("score\tGENE_B_Y\tgene_a\tGene_A_X\tgene_b\tgene_a_y\tgene_b_x\n"
                "0.9\t0.5\tA\t0.1\tB\t0.2\t0.3\n"
                "0.4\t0.9\tB\t0.3\tC\t0.5\t0.7\n")
        net = net_of(tmp_path, text)
        assert net.nodes == ("A", "B", "C")
        assert net.coords.tolist() == [[0.1, 0.2], [0.3, 0.5], [0.7, 0.9]]

    def test_extra_columns_after_the_six_are_ignored_without_header(self, tmp_path):
        net = net_of(tmp_path, "A B 0.1 0.2 0.3 0.5 900 experimental\nB C 0.3 0.5 0.7 0.9 400 db\n")
        assert named_links(net) == [("A", "B"), ("B", "C")]

    def test_hash_lines_are_comments(self, tmp_path):
        net = net_of(tmp_path, "# exported from my layout tool\n" + HEADER + "#A\tC\t9\t9\t9\t9\n" + ROWS)
        assert len(net.links) == 3

    def test_csv_and_quoted_names(self, tmp_path):
        net = net_of(tmp_path, '"TP 53",BRCA1,0,0,1,1\nBRCA1,XPC,1,1,2,0\n', "edges.csv")
        assert net.nodes == ("TP 53", "BRCA1", "XPC")

    def test_crlf_and_fortran_exponents(self, tmp_path):
        net = net_of(tmp_path, "A B 1D-1 2.0e-1 3 5\r\nB C 3 5 7 9\r\n")
        assert net.coords[0].tolist() == [0.1, 0.2]

    def test_duplicates_kept_once_self_loops_dropped_node_kept(self, tmp_path):
        net = net_of(tmp_path, ROWS + "B\tA\t0.3\t0.5\t0.1\t0.2\nD\tD\t0.5\t0.5\t0.5\t0.5\n")
        assert "D" in net.nodes                       # its position is known; it has no links
        assert sorted(map(sorted, named_links(net))) == [["A", "B"], ["A", "C"], ["B", "C"]]

    def test_header_with_coordinate_names_only_needs_two_rows_of_data(self, tmp_path):
        net = net_of(tmp_path, HEADER + "A\tB\t0\t0\t1\t1\n")
        assert net.nodes == ("A", "B") and len(net.links) == 1


class TestErrors:
    def test_node_with_two_positions_cites_both_lines(self, tmp_path):
        err = error_of(tmp_path, HEADER + "A\tB\t0.1\t0.2\t0.3\t0.5\nB\tC\t0.31\t0.5\t0.7\t0.9\n")
        assert err.line == 3 and "line 2" in str(err) and "B" in str(err)

    def test_header_missing_a_column_names_it(self, tmp_path):
        err = error_of(tmp_path, "gene_a\tgene_b\tx\ty\tgene_b_x\tgene_b_y\nA\tB\t0\t0\t1\t1\n")
        assert err.line == 1 and "gene_a_x" in str(err) and "gene_a_y" in str(err)

    def test_two_columns_only_explains_the_format(self, tmp_path):
        err = error_of(tmp_path, "XPC\tCCNH\nPARP1\tNFKB1\n")
        assert err.line == 1 and " ".join(TABLE_COLUMNS) in str(err)

    def test_short_row(self, tmp_path):
        err = error_of(tmp_path, ROWS + "A\tC\t0.1\t0.2\n")
        assert err.line == 4

    def test_non_numeric_coordinate_in_a_data_row(self, tmp_path):
        err = error_of(tmp_path, HEADER + "A\tB\t0.1\tNaN\t0.3\t0.5\n")
        assert err.line == 2 and "coordinate" in str(err)

    def test_repeated_header_column(self, tmp_path):
        err = error_of(tmp_path, HEADER.rstrip("\n") + "\tgene_a\nA\tB\t0\t0\t1\t1\tX\n")
        assert "twice" in str(err)

    def test_only_comments(self, tmp_path):
        assert "no edges" in str(error_of(tmp_path, "# nothing here\n"))

    def test_header_only(self, tmp_path):
        assert "no edges" in str(error_of(tmp_path, HEADER))

    def test_unknown_star_tag_is_still_an_error(self, tmp_path):
        assert "unknown network format" in str(error_of(tmp_path, "*arcs\nA B\n"))

    def test_control_characters_in_names_rejected(self, tmp_path):
        assert "control characters" in str(error_of(tmp_path, "A\x07\tB\t0\t0\t1\t1\n"))


class TestSameAsMedusa:
    def test_shipped_network_as_table_gives_the_same_landscape_points(self, tmp_path):
        medusa = read_network(shipped("stab_network.dat"))
        table = read_network(write(tmp_path / "stab.tsv", table_text(medusa)))
        assert set(table.nodes) == set(medusa.nodes)
        where = {name: tuple(xy) for name, xy in zip(medusa.nodes, medusa.coords.tolist())}
        assert all(where[n] == tuple(xy) for n, xy in zip(table.nodes, table.coords.tolist()))
        expr = read_expression(shipped("expression_a_b.dat"), samples=2)

        def points(net):
            p = landscape_points(net, net.nodes, expr, samples=2)
            return sorted(zip(p.coords[:, 0].tolist(), p.coords[:, 1].tolist(), p.exp.tolist(),
                              p.ctr.tolist(), p.kind))
        # identical up to the order of points (node order follows first appearance in the table)
        assert np.allclose(np.array([r[:4] for r in points(table)]), np.array([r[:4] for r in points(medusa)]),
                           rtol=0, atol=1e-12)

    def test_table_text_round_trips_quoted_names(self, tmp_path):
        net = net_of(tmp_path, '"TP 53",BRCA1,0,0,1,1\nBRCA1,XPC,1,1,2,0\n', "edges.csv")
        again = read_network(write(tmp_path / "again.tsv", table_text(net)))
        assert again.nodes == net.nodes and again.links == net.links
        assert again.coords.tolist() == net.coords.tolist()


class TestCommands:
    def test_land_and_landtop_draw_an_edge_table(self, tmp_path, monkeypatch, capsys):
        monkeypatch.chdir(tmp_path)
        write(tmp_path / "edges.tsv", HEADER + ROWS + "C\tD\t0.7\t0.9\t0.9\t0.1\n")
        write(tmp_path / "expr.dat", "ID Gene S1 S2\np1 A 10 20\np2 B 30 5\np3 C 50 60\np4 D 70 8\n")
        assert main(["land", "expr.dat", "edges.tsv", "--samp", "2", "--landfile", "land.pdf"]) == 0
        assert main(["landtop", "edges.tsv", "--landfile", "top.pdf"]) == 0
        assert (tmp_path / "land.pdf").stat().st_size > 0 and (tmp_path / "top.pdf").stat().st_size > 0
        assert "4 nodes, 4 links" in capsys.readouterr().out

    def test_bad_table_is_input_error_exit_1_naming_file_and_line(self, tmp_path, monkeypatch, capsys):
        monkeypatch.chdir(tmp_path)
        write(tmp_path / "edges.tsv", "XPC\tCCNH\n")
        write(tmp_path / "expr.dat", "ID Gene S1\np1 XPC 10\n")
        assert main(["land", "expr.dat", "edges.tsv", "--landfile", "land.pdf"]) == 1
        err = capsys.readouterr().err
        assert "edges.tsv" in err and "line 1" in err and "gene_a_x" in err
        assert not (tmp_path / "land.pdf").exists()
