"""Live dual execution against the instrumented v1.0 build, and legacy facts pinned live.

The `instr_top` fixture FAILS (never skips) when analysis/viacomplex/oracle/instrumented/bin/
viacomplex_instr is missing. Each run happens in a fresh temp dir (see instr_runner.py).

  A. frozen fixtures still equal a fresh oracle run
  B. overlap_points equals fresh runs on the shipped networks and on seeded random networks
  C. legacy facts (RULE-058 tags, landtop's own error messages), each next to the intended new
     behaviour where they differ
"""

from __future__ import annotations

import numpy as np
import pytest

from .conftest import frozen, shipped, synthetic, synthetic_cases
from .helpers import (assert_points_match, header_count, last_message, medusa_text, pajek_text,
                     ref_dedup, rows_of, write)
from viacomplex.land import load_builtin_model
from viacomplex.network import NetworkFormatError, read_network
from viacomplex.topology import degrees, overlap_points

NODES2 = [("A", 0.1, 0.2), ("B", 0.3, 0.4)]
TWO_POINTS = [(0.2, 0.3, 1.0), (0.2, 0.3, 1.0)]      # A-B linked, k = 1: TO = 1, twice


# ============================================================================ A. frozen fixtures
@pytest.mark.parametrize("name", synthetic_cases())
def test_frozen_fixture_still_equals_a_fresh_oracle_run(name, instr_top, equivalence):
    _, path = synthetic(name)
    run = instr_top(path)
    assert run.points_text is not None, last_message(run)
    assert run.points_text == frozen(name)
    equivalence.record()


# ============================================================================ B. shipped networks
@pytest.mark.parametrize("which", ["gmmodel", "stab_network.dat", "stab_network.net"])
def test_rule025_rule028_rule029_overlap_points_equal_live_oracle_on_shipped_networks(
        which, instr_top, equivalence):
    if which == "gmmodel":
        run = instr_top(None)
        net = load_builtin_model("symbol")[0]
    else:
        run = instr_top(shipped(which))
        net = read_network(shipped(which))
    assert run.points is not None, last_message(run)
    assert header_count(run.header) == 9150
    assert_points_match(rows_of(overlap_points(net, compat_v1=True)), run.points, label=which)
    equivalence.record()


# ============================================================================ B. random networks
def random_network_file(tmp_path, seed: int):
    """Medusa or Pajek (odd seeds), with duplicates, reversed duplicates, self-loops and isolated
    nodes likely. Names are short (v1.0 truncates at 40 characters)."""
    rng = np.random.default_rng(seed)
    n = int(rng.integers(3, 45))
    p = float(rng.uniform(0.03, 0.35))
    names = [f"S{seed}n{i}" for i in range(n)]
    coords = np.round(rng.random((n, 2)), 4)
    edges = [(i, j) if rng.random() < 0.5 else (j, i) for i in range(n) for j in range(i + 1, n)
             if rng.random() < p]
    if not edges:
        edges = [(0, 1)]
    edges = [edges[k] for k in rng.permutation(len(edges))]
    edges += edges[: int(rng.integers(0, 4))]                         # exact duplicates
    edges += [e[::-1] for e in edges[: int(rng.integers(0, 4))]]      # reversed duplicates
    edges += [(int(v), int(v)) for v in rng.integers(0, n, size=int(rng.integers(0, 3)))]  # loops
    nodes = [(nm, x, y) for nm, (x, y) in zip(names, coords)]
    if seed % 2:
        path = write(tmp_path / f"r{seed}.net", pajek_text(nodes, [(a + 1, b + 1) for a, b in edges]))
    else:
        path = write(tmp_path / f"r{seed}.dat", medusa_text([(names[a], names[b]) for a, b in edges], nodes))
    return path, names, [(names[a], names[b]) for a, b in edges]


@pytest.mark.parametrize("seed", range(1, 11))
def test_rule010_rule025_rule028_rule029_random_networks_equal_live_oracle(tmp_path, seed, instr_top,
                                                                            equivalence):
    path, names, edges = random_network_file(tmp_path, seed)
    run = instr_top(path)
    assert run.points is not None, last_message(run)
    net = read_network(path)
    links = ref_dedup(edges)
    assert {frozenset((net.nodes[a], net.nodes[b])) for a, b in net.links} == {frozenset(e) for e in links}
    assert header_count(run.header) == len(run.points)
    assert_points_match(rows_of(overlap_points(net, compat_v1=True)), run.points, label=f"seed {seed}")
    equivalence.record()


# ============================================================================ C. legacy facts
class TestRule058Tags:
    @pytest.mark.parametrize("tag", ["*edges", "*Edges"])
    def test_rule058_v1_landtop_accepts_two_medusa_capitalisations(self, tmp_path, tag, instr_top, equivalence):
        path = write(tmp_path / "n.dat", medusa_text([("A", "B")], NODES2, head=tag))
        run = instr_top(path)
        assert run.points == [pytest.approx(r, rel=1e-6) for r in TWO_POINTS]
        assert_points_match(rows_of(overlap_points(read_network(path), compat_v1=True)), run.points, label=tag)
        equivalence.record()

    @pytest.mark.parametrize("tag", ["*EDGES", "*eDGES"])
    def test_rule058_v1_landtop_rejects_other_medusa_capitalisations_new_accepts(self, tmp_path, tag,
                                                                                instr_top, equivalence):
        path = write(tmp_path / "n.dat", medusa_text([("A", "B")], NODES2, head=tag))
        run = instr_top(path)
        assert "Inconsistent network format" in last_message(run)
        assert run.points is None
        # intended difference (D-05): the shared reader accepts it
        assert rows_of(overlap_points(read_network(path), compat_v1=True)) == [pytest.approx(r) for r in TWO_POINTS]
        equivalence.record()

    @pytest.mark.parametrize("tag", ["*vertices", "*Vertices"])
    def test_rule058_rule060_v1_landtop_accepts_two_pajek_capitalisations(self, tmp_path, tag, instr_top,
                                                                          equivalence):
        path = write(tmp_path / "n.net", pajek_text(NODES2, [(1, 2)], head=tag))
        run = instr_top(path)
        assert run.points == [pytest.approx(r, rel=1e-6) for r in TWO_POINTS]
        assert_points_match(rows_of(overlap_points(read_network(path), compat_v1=True)), run.points, label=tag)
        equivalence.record()

    def test_rule058_v1_landtop_rejects_upper_case_vertices_new_accepts(self, tmp_path, instr_top, equivalence):
        path = write(tmp_path / "n.net", pajek_text(NODES2, [(1, 2)], head="*VERTICES"))
        run = instr_top(path)
        assert "Inconsistent network format" in last_message(run)
        assert run.points is None
        assert rows_of(overlap_points(read_network(path), compat_v1=True)) == [pytest.approx(r) for r in TWO_POINTS]
        equivalence.record()

    def test_rule060_v1_landtop_ignores_the_pajek_separator_text_and_weights(self, tmp_path, instr_top,
                                                                             equivalence):
        nodes = [("A", 0, 0), ("B", 1, 0), ("C", 0, 1)]
        path = write(tmp_path / "n.net", pajek_text(nodes, [(1, 2), (2, 3)], sep_tag="*Arcs", weights=True))
        run = instr_top(path)
        assert run.points is not None
        assert_points_match(rows_of(overlap_points(read_network(path), compat_v1=True)), run.points, label="*Arcs")
        equivalence.record()


class TestLandtopMessages:
    """landtop's messages; where land prints something else, the land wording is noted."""

    @pytest.mark.parametrize("text", [
        "*edges\nA B\n*nodes\nA 0 0\n",                 # 1 node (< 2)
        "*edges\n*nodes\nA 0 0\nB 1 1\n",               # 0 edges (< 1)
    ], ids=["one_node", "zero_edges"])
    def test_rule059_v1_landtop_says_error_in_network_format_not_land_wording(self, tmp_path, text,
                                                                              instr_top, equivalence):
        # landtop.f90:91 " Error in network format"; land (landsub.f90:283) says
        # " Error in network file format"
        path = write(tmp_path / "n.dat", text)
        run = instr_top(path)
        msg = last_message(run)
        assert "Error in network format" in msg and "network file format" not in msg
        assert run.points is None
        with pytest.raises(NetworkFormatError):
            read_network(path)
        equivalence.record()

    @pytest.mark.parametrize("text", [
        "*edges\nA B\nB C\n",                            # no *nodes separator
        "*edges\nA B\n*Nodes\nA 0 0\nB 1 1\n",           # separator is case-sensitive in v1.0
    ], ids=["no_separator", "capital_Nodes"])
    def test_rule059_v1_missing_separator_fails_nondeterministically(self, tmp_path, text, instr_top,
                                                                     equivalence):
        # landtop.f90:79-89 counts with the uninitialised `linha` and `j` (SEC-004). Observed over
        # 15 runs each: " Error in network format" (most), " Error reading nodes/edges in network
        # file! ...line: N ?", or a gfortran "Error allocating <huge> bytes" abort. Always no points.
        path = write(tmp_path / "n.dat", text)
        run = instr_top(path)
        msg = last_message(run)
        assert run.points is None and "Running..." not in msg
        assert ("Error in network format" in msg or "Error reading nodes in network file!" in msg
                or "Error reading edges in network file!" in msg or "Error allocating" in msg), msg
        equivalence.record()

    def test_rule059_new_reader_missing_separator_is_an_error_and_capital_nodes_is_accepted(self, tmp_path):
        with pytest.raises(NetworkFormatError):
            read_network(write(tmp_path / "a.dat", "*edges\nA B\nB C\n"))
        net = read_network(write(tmp_path / "b.dat", "*edges\nA B\n*Nodes\nA 0 0\nB 1 1\n"))
        assert len(overlap_points(net, compat_v1=True)) == 2

    def test_rule059_rule066_v1_node_read_error_counts_node_index_not_file_line(self, tmp_path, instr_top,
                                                                               equivalence):
        path = write(tmp_path / "n.dat", "*edges\nA B\n*nodes\nA x y\nB 1 1\n")
        run = instr_top(path)
        assert "Error reading nodes in network file! ...line:     1 ?" in last_message(run)
        assert run.points is None
        with pytest.raises(NetworkFormatError) as ei:     # new: the real file line
            read_network(path)
        assert ei.value.line == 4
        equivalence.record()

    def test_rule061_rule066_v1_node_edge_message_gives_the_deduplicated_position(self, tmp_path, instr_top,
                                                                                 equivalence):
        # A-B at line 2 is dropped by de-dup (B-A follows), so A-FOO (file line 3) is link 1
        path = write(tmp_path / "n.dat", "*edges\nA B\nA FOO\nB A\n*nodes\nA 0 0\nB 1 1\n")
        run = instr_top(path)
        assert "Error in node-edge correpondence! ...edge line:     1 ?" in last_message(run)
        assert run.points is None
        with pytest.raises(NetworkFormatError) as ei:
            read_network(path)
        assert ei.value.line == 3
        equivalence.record()

    def test_rule060_rule061_v1_pajek_edge_index_beyond_n_is_a_node_edge_error(self, tmp_path, instr_top,
                                                                              equivalence):
        path = write(tmp_path / "n.net", pajek_text(NODES2, [(1, 3)]))
        run = instr_top(path)
        assert "Error in node-edge correpondence! ...edge line:     1 ?" in last_message(run)
        assert run.points is None
        with pytest.raises(NetworkFormatError) as ei:
            read_network(path)
        assert ei.value.line == 5
        equivalence.record()

    def test_rule060_v1_pajek_header_without_count_reads_the_count_from_the_next_line(self, tmp_path, instr_top,
                                                                                     equivalence):
        # list-directed `read(2,*) cabe, nnodes` continues onto line 2 and takes N = 1 from it,
        # so v1.0 does not print " Error reading pajek format" but fails later on an edge
        path = write(tmp_path / "n.net", '*Vertices\n1 "A" 0.1 0.2\n2 "B" 0.3 0.4\n*Edges\n1 2\n')
        run = instr_top(path)
        msg = last_message(run)
        assert "Error reading pajek format" not in msg
        assert "Error reading edges in network file! ...line:     2 ?" in msg
        assert run.points is None
        with pytest.raises(NetworkFormatError) as ei:
            read_network(path)
        assert ei.value.line == 1
        equivalence.record()

    def test_rule066_v1_missing_network_file_message(self, instr_raw, equivalence):
        run = instr_raw("landtop missing.dat\nexit\n")
        assert 'Error opening "network data" file' in last_message(run)
        assert run.points is None
        equivalence.record()

    def test_v1_landtop_without_argument_expects_a_parameter_new_cli_uses_builtin(self, instr_raw, equivalence):
        # ViaComplex_cl.f90:82-84: v1.0 prints " Expecting parameter" and runs nothing; the new
        # CLI treats an omitted network as the built-in model (test_cli.py)
        run = instr_raw("landtop\nexit\n")
        assert "Expecting parameter" in last_message(run)
        assert run.points is None
        equivalence.record()


class TestLiveStructure:
    def test_rule010_rule029_v1_self_loops_only_completes_with_zero_points(self, tmp_path, instr_top, equivalence):
        path = write(tmp_path / "n.dat", medusa_text([("A", "A"), ("B", "B")], NODES2))
        run = instr_top(path)
        assert header_count(run.header) == 0 and run.points == []
        assert "Results are available" in last_message(run)
        net = read_network(path)
        assert degrees(net).tolist() == [0, 0]
        assert len(overlap_points(net, compat_v1=True)) == 0
        equivalence.record()

    def test_rule026_rule027_v1_hands_only_x_y_to_to_the_plotter(self, instr_top, equivalence):
        # kviz (RULE-026), clustering and ligmat (RULE-027) never reach landdata_top
        run = instr_top(None)
        assert run.points and all(len(r) == 3 for r in run.points)
        equivalence.record()

    def test_rule028_v1_isolated_node_contributes_no_points(self, tmp_path, instr_top, equivalence):
        nodes = [("A", 0, 0), ("B", 1, 0), ("C", 0, 1), ("Z", 5, 5)]
        path = write(tmp_path / "n.dat", medusa_text([("A", "B"), ("B", "C")], nodes))
        run = instr_top(path)
        assert len(run.points) == 6
        assert all(abs(x) <= 1 and abs(y) <= 1 for x, y, _ in run.points)   # nothing near Z (5, 5)
        assert_points_match(rows_of(overlap_points(read_network(path), compat_v1=True)), run.points, label="isolated")
        equivalence.record()
