"""viacomplex.network.read_network on Medusa files (default behaviour, contract-based).

Legacy: landsub.f90:259-324 (format tag), 268-322 (Medusa), 466-524 (de-dup and node-edge check).
  RULE-057 tag detection (fixed: case-insensitive, same tags as landtop, Q5)
  RULE-059 Medusa structure: edges until `*nodes`, then `name x y`; >= 1 edge, >= 2 nodes
  RULE-010 de-duplication keeps the LAST occurrence (position and orientation); self-loops dropped
  RULE-061 an edge endpoint that is not a node is an error at the edge's FILE line (fixed)
  RULE-001/Q5 names are never truncated; case-sensitive; duplicate node names are an error (new)
"""

from __future__ import annotations

import numpy as np
import pytest

from .conftest import shipped
from .helpers import medusa_text, ref_dedup, ref_medusa, write
from viacomplex.network import Network, NetworkFormatError, read_network

N4 = [("A", 0.1, 0.2), ("B", 0.3, 0.5), ("C", 0.7, 0.9), ("D", 0.2, 0.8)]


def net_of(tmp_path, text: str, name: str = "net.dat") -> Network:
    return read_network(write(tmp_path / name, text))


def named_links(net: Network) -> list[tuple[str, str]]:
    return [(net.nodes[a], net.nodes[b]) for a, b in net.links]


def error_of(tmp_path, text: str) -> NetworkFormatError:
    with pytest.raises(NetworkFormatError) as ei:
        net_of(tmp_path, text)
    return ei.value


# ----------------------------------------------------------------------------- shipped files
class TestShippedMedusa:
    def test_rule059_netmod_ini_has_180_nodes_1175_links_labels_1_to_180(self):
        net = read_network(shipped("netmod.ini"))
        assert net.format == "medusa"
        assert net.nodes == tuple(str(i) for i in range(1, 181))
        assert len(net.links) == 1175
        assert isinstance(net.coords, np.ndarray) and net.coords.shape == (180, 2)
        assert net.coords.dtype == np.float64

    def test_rule059_netmod_ini_first_and_last_node_coordinates(self):
        net = read_network(shipped("netmod.ini"))
        assert net.coords[0].tolist() == [0.5381, 0.6085]
        assert net.coords[179].tolist() == [0.7159, 0.4289]

    def test_rule010_netmod_ini_links_are_its_edges_in_file_order_0_based(self):
        # netmod.ini has no duplicates or self-loops; edge `176 31` is the first, `129 142` the last
        net = read_network(shipped("netmod.ini"))
        assert net.links[0] == (175, 30)
        assert net.links[1] == (105, 96)
        assert net.links[-1] == (128, 141)

    def test_rule059_stab_network_dat_gene_symbol_nodes(self):
        net = read_network(shipped("stab_network.dat"))
        assert net.format == "medusa"
        assert len(net.nodes) == 180 and len(net.links) == 1175
        assert net.nodes[0] == "AKT1" and net.coords[0].tolist() == [0.397, 0.389]
        assert named_links(net)[0] == ("XPC", "CCNH")
        assert named_links(net)[-1] == ("POLE", "RAD17")

    def test_rule010_stab_network_dat_matches_reference_reader(self):
        path = shipped("stab_network.dat")
        nodes, coords, edges = ref_medusa(path)
        net = read_network(path)
        assert list(net.nodes) == nodes
        assert named_links(net) == ref_dedup(edges)
        assert net.coords.tolist() == [list(coords[n]) for n in nodes]


# ----------------------------------------------------------------------------- format tag
class TestFormatTag:
    @pytest.mark.parametrize("tag", ["*edges", "*Edges", "*EDGES", "*eDgEs"])
    def test_rule057_medusa_tag_is_case_insensitive(self, tmp_path, tag):
        net = net_of(tmp_path, medusa_text([("A", "B")], N4[:2], head=tag))
        assert net.format == "medusa" and named_links(net) == [("A", "B")]

    @pytest.mark.parametrize("sep", ["*nodes", "*Nodes", "*NODES"])
    def test_rule059_nodes_separator_is_case_insensitive(self, tmp_path, sep):
        # v1.0 compared to '*nodes' exactly; '*Nodes' was a format error (pinned live)
        net = net_of(tmp_path, medusa_text([("A", "B")], N4[:2], sep_tag=sep))
        assert net.nodes == ("A", "B")

    def test_rule057_leading_blank_lines_before_tag_are_skipped(self, tmp_path):
        net = net_of(tmp_path, "\n  \n" + medusa_text([("A", "B")], N4[:2]))
        assert net.format == "medusa" and net.nodes == ("A", "B")

    @pytest.mark.parametrize("first", ["edges", "A B", "*network", "*node"])
    def test_rule057_unknown_first_token_is_an_error_on_line_1(self, tmp_path, first):
        err = error_of(tmp_path, first + "\nA B\n*nodes\nA 0 0\nB 1 1\n")
        assert err.line == 1

    def test_untagged_file_with_leading_comment_fails_at_first_data_row(self, tmp_path):
        # untagged files are edge tables (v2), where `#` lines are comments: the first row checked is
        # line 2, which is not a valid edge-table row
        err = error_of(tmp_path, "# comment\nA B\n*nodes\nA 0 0\nB 1 1\n")
        assert err.line == 2 and "gene_a_x" in str(err)

    def test_rule057_empty_file_is_an_error(self, tmp_path):
        with pytest.raises(NetworkFormatError):
            net_of(tmp_path, "")

    def test_rule057_blank_only_file_is_an_error(self, tmp_path):
        with pytest.raises(NetworkFormatError):
            net_of(tmp_path, "\n \n\t\n")

    def test_network_format_error_is_a_value_error(self):
        assert issubclass(NetworkFormatError, ValueError)


# ----------------------------------------------------------------------------- layout
class TestLayout:
    def test_rule059_blank_lines_crlf_commas_and_extra_columns(self, tmp_path):
        text = ("*edges\t\r\n\r\nA,B\r\n  B   C  0.5 extra\r\n\r\n*nodes\t\t\r\n\r\nA,0.1,0.2\r\n"
                "B 0.3 0.5 red\r\n\r\nC\t0.7\t0.9\r\n\r\n")
        net = net_of(tmp_path, text)
        assert net.nodes == ("A", "B", "C")
        assert net.coords.tolist() == [[0.1, 0.2], [0.3, 0.5], [0.7, 0.9]]
        assert named_links(net) == [("A", "B"), ("B", "C")]

    def test_rule059_node_order_is_file_order_not_sorted_and_isolated_nodes_kept(self, tmp_path):
        net = net_of(tmp_path, medusa_text([("D", "C")], [("D", 0.5, 0.5), ("A", 0, 0), ("C", 1, 1)]))
        assert net.nodes == ("D", "A", "C")
        assert net.links == ((0, 2),)

    def test_rule059_exponent_and_negative_coordinates(self, tmp_path):
        net = net_of(tmp_path, medusa_text([("A", "B")], [("A", "-1.5e-1", "2E2"), ("B", "+3", ".25")]))
        assert net.coords.tolist() == [[-0.15, 200.0], [3.0, 0.25]]

    def test_rule059_links_are_a_tuple_of_int_pairs(self, tmp_path):
        net = net_of(tmp_path, medusa_text([("A", "B"), ("B", "C")], N4[:3]))
        assert isinstance(net.links, tuple)
        assert all(isinstance(l, tuple) and len(l) == 2 and all(isinstance(i, int) for i in l)
                   for l in net.links)
        assert isinstance(net.nodes, tuple)

    def test_network_is_frozen(self, tmp_path):
        net = net_of(tmp_path, medusa_text([("A", "B")], N4[:2]))
        with pytest.raises(Exception):
            net.nodes = ("X",)


class TestStructureErrors:
    def test_rule059_missing_nodes_section_is_an_error(self, tmp_path):
        # v1.0 read an uninitialised counter here (pinned live: "Error in network file format")
        with pytest.raises(NetworkFormatError):
            net_of(tmp_path, "*edges\nA B\nB C\n")

    def test_rule059_zero_edges_is_an_error(self, tmp_path):
        with pytest.raises(NetworkFormatError):
            net_of(tmp_path, "*edges\n*nodes\nA 0 0\nB 1 1\n")

    def test_rule059_one_node_is_an_error(self, tmp_path):
        with pytest.raises(NetworkFormatError):
            net_of(tmp_path, "*edges\nA A\n*nodes\nA 0 0\n")

    def test_rule059_one_edge_two_nodes_is_the_minimum(self, tmp_path):
        net = net_of(tmp_path, "*edges\nA B\n*nodes\nA 0 0\nB 1 1\n")
        assert len(net.nodes) == 2 and len(net.links) == 1

    def test_rule059_only_self_loops_is_valid_with_zero_links(self, tmp_path):
        # one edge line is present, so the structure is valid; de-dup then drops it (RULE-010)
        net = net_of(tmp_path, "*edges\nA A\n*nodes\nA 0 0\nB 1 1\n")
        assert net.links == ()

    def test_rule059_non_numeric_coordinate_reports_its_file_line(self, tmp_path):
        err = error_of(tmp_path, "*edges\nA B\n*nodes\nA 0 0\nB x 1\n")
        assert err.line == 5

    def test_rule059_node_line_with_two_fields_reports_its_file_line(self, tmp_path):
        err = error_of(tmp_path, "*edges\nA B\n*nodes\nA 0 0\nB 1\n")
        assert err.line == 5

    def test_rule059_edge_line_with_one_field_reports_its_file_line(self, tmp_path):
        err = error_of(tmp_path, "*edges\nA B\n\nC\n*nodes\nA 0 0\nB 1 1\nC 2 2\n")
        assert err.line == 4

    def test_duplicate_node_name_is_an_error(self, tmp_path):
        # new validation; v1.0 kept both and attached links to the last one (pinned live)
        with pytest.raises(NetworkFormatError):
            net_of(tmp_path, "*edges\nA B\n*nodes\nA 0 0\nB 1 1\nA 2 2\n")


# ----------------------------------------------------------------------------- de-duplication
class TestDedup:
    def test_rule010_contract_example(self, tmp_path):
        # [A-B, C-D, B-A, A-A, C-D] -> [(B,A), (C,D)]: last occurrence, its orientation and position
        net = net_of(tmp_path, medusa_text([("A", "B"), ("C", "D"), ("B", "A"), ("A", "A"), ("C", "D")], N4))
        assert named_links(net) == [("B", "A"), ("C", "D")]
        assert net.links == ((1, 0), (2, 3))

    def test_rule010_card_example(self, tmp_path):
        # [A-B, B-A, A-B, C-C, B-D] -> [A-B (3rd occurrence), B-D]
        net = net_of(tmp_path, medusa_text([("A", "B"), ("B", "A"), ("A", "B"), ("C", "C"), ("B", "D")], N4))
        assert named_links(net) == [("A", "B"), ("B", "D")]

    def test_rule010_self_loops_always_dropped_even_when_repeated(self, tmp_path):
        net = net_of(tmp_path, medusa_text([("A", "A"), ("A", "B"), ("A", "A"), ("B", "B")], N4[:2]))
        assert named_links(net) == [("A", "B")]

    def test_rule010_last_occurrence_position_moves_link_later(self, tmp_path):
        edges = [("A", "B"), ("B", "C"), ("C", "D"), ("B", "A")]
        net = net_of(tmp_path, medusa_text(edges, N4))
        assert named_links(net) == [("B", "C"), ("C", "D"), ("B", "A")]

    def test_rule010_triplicate_mixed_orientation_keeps_last(self, tmp_path):
        edges = [("C", "D"), ("D", "C"), ("A", "B"), ("C", "D"), ("D", "C")]
        net = net_of(tmp_path, medusa_text(edges, N4))
        assert named_links(net) == [("A", "B"), ("D", "C")]

    def test_rule010_dedup_is_idempotent(self, tmp_path):
        edges = [("A", "B"), ("C", "D"), ("B", "A"), ("A", "A"), ("C", "D"), ("B", "C"), ("C", "B")]
        once = net_of(tmp_path, medusa_text(edges, N4))
        again = net_of(tmp_path, medusa_text(named_links(once), N4), "again.dat")
        assert again.links == once.links

    def test_rule010_matches_literal_legacy_algorithm_on_random_edge_lists(self, tmp_path):
        rng = np.random.default_rng(12345)
        names = ["n0", "n1", "n2", "n3", "n4", "n5"]
        nodes = [(n, i / 10, i / 7) for i, n in enumerate(names)]
        for trial in range(40):
            edges = [(names[a], names[b]) for a, b in rng.integers(0, 6, size=(int(rng.integers(1, 25)), 2))]
            net = net_of(tmp_path, medusa_text(edges, nodes), f"r{trial}.dat")
            assert named_links(net) == ref_dedup(edges), f"trial {trial}: {edges}"


# ----------------------------------------------------------------------------- node-edge check
class TestNodeEdgeCorrespondence:
    def test_rule061_unknown_endpoint_reports_the_edge_file_line(self, tmp_path):
        # file line 5 holds `C FOO`; v1.0 reported "edge line: 4" (its position in the link list)
        err = error_of(tmp_path, "*edges\nA B\nB C\nA C\nC FOO\n*nodes\nA 0 0\nB 1 1\nC 2 2\n")
        assert err.line == 5

    def test_rule061_line_counts_file_lines_after_duplicates_and_blanks(self, tmp_path):
        # v1.0 reported "edge line: 2" here (de-duplicated position); the file line is 7
        text = "*edges\nA B\nB A\n\nA B\n\nB FOO\n*nodes\nA 0 0\nB 1 1\nC 2 2\n"
        assert error_of(tmp_path, text).line == 7

    def test_rule061_unknown_first_endpoint_too(self, tmp_path):
        assert error_of(tmp_path, "*edges\nA B\nFOO A\n*nodes\nA 0 0\nB 1 1\n").line == 3

    def test_rule061_unknown_endpoint_in_a_self_loop_is_still_an_error(self, tmp_path):
        # contract: every edge endpoint must be a node (v1.0 dropped the self-loop before checking)
        with pytest.raises(NetworkFormatError):
            net_of(tmp_path, "*edges\nA B\nFOO FOO\n*nodes\nA 0 0\nB 1 1\n")


# ----------------------------------------------------------------------------- names
class TestNames:
    def test_rule001_names_longer_than_40_characters_are_kept_in_full(self, tmp_path):
        long_a = "N" * 45 + "a"
        long_b = "N" * 45 + "b"   # v1.0 (character*40) would see these two as the same name
        net = net_of(tmp_path, medusa_text([(long_a, long_b)], [(long_a, 0, 0), (long_b, 1, 1)]))
        assert net.nodes == (long_a, long_b)
        assert net.links == ((0, 1),)

    def test_rule001_names_equal_in_first_40_characters_are_not_duplicates(self, tmp_path):
        a, b = "X" * 40 + "1", "X" * 40 + "2"
        net = net_of(tmp_path, medusa_text([(a, b), (b, a)], [(a, 0, 0), (b, 1, 1)]))
        assert len(net.nodes) == 2 and named_links(net) == [(b, a)]

    def test_rule061_names_are_case_sensitive(self, tmp_path):
        # `a` is not the node `A`
        err = error_of(tmp_path, "*edges\nA B\na B\n*nodes\nA 0 0\nB 1 1\n")
        assert err.line == 3

    def test_case_variants_are_distinct_nodes_not_duplicates(self, tmp_path):
        net = net_of(tmp_path, medusa_text([("abc", "ABC")], [("abc", 0, 0), ("ABC", 1, 1)]))
        assert net.nodes == ("abc", "ABC")

    def test_rule034_slash_is_an_ordinary_character_in_names(self, tmp_path):
        # Phase 1 decision; v1.0's list-directed reader ended a record at '/'
        net = net_of(tmp_path, medusa_text([("A/1", "B")], [("A/1", 0, 0), ("B", 1, 1)]))
        assert net.nodes == ("A/1", "B")
