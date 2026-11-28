"""viacomplex.network.read_network on Pajek files (default behaviour, contract-based).

Legacy: landsub.f90:286-323 (dead in land, RULE-057) and landtop.f90:136-197 (live in landtop).
  RULE-057 land now reads Pajek (intended difference; v1.0 printed "Inconsistent network format")
  RULE-058 land and landtop accept the same case-insensitive tags
  RULE-060 `*Vertices N`, N vertex lines `idx name x y`, `*Edges`/`*Arcs`, then `i j [w]`.
           Fixed: the declared idx identifies the vertex and must be 1..N exactly once; N is checked.
  RULE-010 / RULE-061 as for Medusa
"""

from __future__ import annotations

import pytest

from .conftest import shipped
from .helpers import write
from viacomplex.network import Network, NetworkFormatError, read_network

SMALL = ('*Vertices 3\n1 "A" 0.1 0.2\n2 "B" 0.3 0.4\n3 "C" 0.5 0.6\n*Edges\n1 2\n2 3 1\n')


def net_of(tmp_path, text: str, name: str = "net.net") -> Network:
    return read_network(write(tmp_path / name, text))


def named_links(net: Network) -> list[tuple[str, str]]:
    return [(net.nodes[a], net.nodes[b]) for a, b in net.links]


def error_of(tmp_path, text: str) -> NetworkFormatError:
    with pytest.raises(NetworkFormatError) as ei:
        net_of(tmp_path, text)
    return ei.value


# ----------------------------------------------------------------------------- shipped file
class TestShippedPajek:
    def test_rule057_rule060_stab_network_net_is_read(self):
        net = read_network(shipped("stab_network.net"))
        assert net.format == "pajek"
        assert len(net.nodes) == 180
        assert len(net.links) == 1175
        assert net.coords.shape == (180, 2)

    def test_rule060_first_and_last_vertex_quotes_stripped_pixel_coordinates_kept(self):
        net = read_network(shipped("stab_network.net"))
        assert net.nodes[0] == "CAST" and net.coords[0].tolist() == [166.68, 95.94]
        assert net.nodes[179] == "OGG1" and net.coords[179].tolist() == [570.24, 228.72]

    def test_rule060_first_edge_and_weight_column_ignored(self):
        # first edge line `123 104 1`, last `27 42 1`
        net = read_network(shipped("stab_network.net"))
        assert net.links[0] == (122, 103)
        assert net.links[-1] == (26, 41)

    def test_rule060_quoted_names_are_trimmed_atr_and_bad(self):
        # The shipped file quotes two names with trailing blanks: "ATR  " (vertex 59) and
        # "BAD  " (vertex 169). v1.0 stored them in character*40, where trailing blanks do not
        # count, so they match the expression IDs ATR and BAD. ASSUMED CONTRACT: the reader trims
        # surrounding whitespace inside quotes (otherwise these nodes could never match any ID).
        net = read_network(shipped("stab_network.net"))
        assert net.nodes[58] == "ATR"
        assert net.nodes[168] == "BAD"

    def test_rule057_pajek_and_medusa_stab_networks_have_the_same_nodes_and_links(self):
        pajek = read_network(shipped("stab_network.net"))
        medusa = read_network(shipped("stab_network.dat"))
        assert sorted(pajek.nodes) == sorted(medusa.nodes)
        assert {frozenset(l) for l in named_links(pajek)} == {frozenset(l) for l in named_links(medusa)}
        # and in the same order, as unordered pairs
        assert [frozenset(l) for l in named_links(pajek)] == [frozenset(l) for l in named_links(medusa)]


# ----------------------------------------------------------------------------- layout
class TestPajekLayout:
    def test_rule060_small_file(self, tmp_path):
        net = net_of(tmp_path, SMALL)
        assert net.format == "pajek"
        assert net.nodes == ("A", "B", "C")
        assert net.coords.tolist() == [[0.1, 0.2], [0.3, 0.4], [0.5, 0.6]]
        assert net.links == ((0, 1), (1, 2))

    @pytest.mark.parametrize("vtag", ["*Vertices", "*vertices", "*VERTICES", "*vErTiCeS"])
    def test_rule057_rule058_vertices_tag_is_case_insensitive(self, tmp_path, vtag):
        net = net_of(tmp_path, SMALL.replace("*Vertices", vtag))
        assert net.format == "pajek" and len(net.nodes) == 3

    @pytest.mark.parametrize("etag", ["*Edges", "*edges", "*EDGES", "*Arcs", "*arcs", "*ARCS"])
    def test_rule060_edges_or_arcs_separator_is_case_insensitive(self, tmp_path, etag):
        net = net_of(tmp_path, SMALL.replace("*Edges", etag))
        assert net.links == ((0, 1), (1, 2))

    def test_rule060_unquoted_names(self, tmp_path):
        net = net_of(tmp_path, "*Vertices 2\n1 A 0 0\n2 B 1 1\n*Edges\n1 2\n")
        assert net.nodes == ("A", "B")

    def test_rule060_quoted_name_may_contain_spaces(self, tmp_path):
        net = net_of(tmp_path, '*Vertices 2\n1 "DNA ligase IV" 0 0\n2 "B" 1 1\n*Edges\n1 2\n')
        assert net.nodes == ("DNA ligase IV", "B")

    def test_rule060_crlf_tabs_blank_lines_anywhere_and_extra_columns(self, tmp_path):
        text = ('\r\n*Vertices\t3\t\t\r\n\r\n1\t"A"\t0.1\t0.2\tic Red\r\n2 "B" 0.3 0.4\r\n\r\n'
                '3\t"C"\t0.5\t0.6\r\n\r\n*Edges\t\t\t\r\n\r\n1 2 1\r\n\r\n2\t3\t0.5\r\n\r\n')
        net = net_of(tmp_path, text)
        assert net.nodes == ("A", "B", "C")
        assert net.links == ((0, 1), (1, 2))

    def test_rule060_vertices_identified_by_declared_index_not_line_order(self, tmp_path):
        # v1.0 used line order: edge `1 2` would have meant C-A here
        text = '*Vertices 3\n3 "C" 0.5 0.6\n1 "A" 0.1 0.2\n2 "B" 0.3 0.4\n*Edges\n1 2\n3 1\n'
        net = net_of(tmp_path, text)
        assert named_links(net) == [("A", "B"), ("C", "A")]
        coord = {n: net.coords[i].tolist() for i, n in enumerate(net.nodes)}
        assert coord == {"A": [0.1, 0.2], "B": [0.3, 0.4], "C": [0.5, 0.6]}

    def test_rule010_pajek_dedup_and_self_loops(self, tmp_path):
        text = ('*Vertices 4\n1 "A" 0 0\n2 "B" 1 0\n3 "C" 0 1\n4 "D" 1 1\n'
                "*Edges\n1 2\n3 4\n2 1\n1 1\n3 4\n")
        net = net_of(tmp_path, text)
        assert named_links(net) == [("B", "A"), ("C", "D")]

    def test_rule001_pajek_names_not_truncated(self, tmp_path):
        a, b = "P" * 50 + "x", "P" * 50 + "y"
        net = net_of(tmp_path, f'*Vertices 2\n1 "{a}" 0 0\n2 "{b}" 1 1\n*Edges\n1 2\n')
        assert net.nodes == (a, b)


# ----------------------------------------------------------------------------- validation
class TestPajekErrors:
    @pytest.mark.parametrize("head", ["*Vertices", "*Vertices abc", "*Vertices 0", "*Vertices -3",
                                      "*Vertices 2.5"])
    def test_rule060_vertex_count_must_be_a_positive_integer(self, tmp_path, head):
        err = error_of(tmp_path, head + '\n1 "A" 0 0\n2 "B" 1 1\n*Edges\n1 2\n')
        assert err.line == 1

    def test_rule060_fewer_vertex_lines_than_declared_is_an_error_at_the_separator(self, tmp_path):
        # v1.0 trusted N (SEC-005); here the *Edges tag on file line 4 arrives too early
        err = error_of(tmp_path, '*Vertices 3\n1 "A" 0 0\n2 "B" 1 1\n*Edges\n1 2\n')
        assert err.line == 4

    def test_rule060_more_vertex_lines_than_declared_is_an_error_at_the_extra_line(self, tmp_path):
        err = error_of(tmp_path, '*Vertices 2\n1 "A" 0 0\n2 "B" 1 1\n3 "C" 2 2\n*Edges\n1 2\n')
        assert err.line == 4

    def test_rule060_file_ending_inside_the_vertex_list_is_an_error(self, tmp_path):
        with pytest.raises(NetworkFormatError):
            net_of(tmp_path, '*Vertices 3\n1 "A" 0 0\n2 "B" 1 1\n')

    def test_rule060_missing_edges_separator_is_an_error(self, tmp_path):
        with pytest.raises(NetworkFormatError):
            net_of(tmp_path, '*Vertices 2\n1 "A" 0 0\n2 "B" 1 1\n')

    @pytest.mark.parametrize("idx", ["0", "4", "x", "1.5", "-1"])
    def test_rule060_vertex_index_out_of_range_or_not_integer_reports_its_line(self, tmp_path, idx):
        err = error_of(tmp_path, f'*Vertices 3\n1 "A" 0 0\n{idx} "B" 1 1\n3 "C" 2 2\n*Edges\n1 3\n')
        assert err.line == 3

    def test_rule060_repeated_vertex_index_reports_its_line(self, tmp_path):
        err = error_of(tmp_path, '*Vertices 3\n1 "A" 0 0\n2 "B" 1 1\n2 "C" 2 2\n*Edges\n1 2\n')
        assert err.line == 4

    def test_rule060_non_numeric_coordinate_reports_its_line(self, tmp_path):
        err = error_of(tmp_path, '*Vertices 2\n1 "A" 0 0\n2 "B" 1 y\n*Edges\n1 2\n')
        assert err.line == 3

    def test_rule060_vertex_line_missing_a_coordinate_reports_its_line(self, tmp_path):
        err = error_of(tmp_path, '*Vertices 2\n1 "A" 0\n2 "B" 1 1\n*Edges\n1 2\n')
        assert err.line == 2

    @pytest.mark.parametrize("edge", ["0 1", "1 3", "4 2", "-1 2"])
    def test_rule061_edge_index_out_of_range_reports_its_file_line(self, tmp_path, edge):
        err = error_of(tmp_path, f'*Vertices 2\n1 "A" 0 0\n2 "B" 1 1\n*Edges\n1 2\n{edge}\n')
        assert err.line == 6

    @pytest.mark.parametrize("edge", ["1 x", "a b", "1", "1.5 2"])
    def test_rule060_malformed_edge_line_reports_its_file_line(self, tmp_path, edge):
        err = error_of(tmp_path, f'*Vertices 2\n1 "A" 0 0\n2 "B" 1 1\n*Edges\n\n{edge}\n')
        assert err.line == 6

    def test_duplicate_pajek_vertex_name_is_an_error(self, tmp_path):
        with pytest.raises(NetworkFormatError):
            net_of(tmp_path, '*Vertices 3\n1 "A" 0 0\n2 "B" 1 1\n3 "A" 2 2\n*Edges\n1 2\n')
