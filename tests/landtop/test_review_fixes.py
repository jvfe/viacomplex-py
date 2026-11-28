"""Regressions for the landtop architecture review (TRANSFORMATION_NOTES.md, Architecture review)."""
from __future__ import annotations

import numpy as np
import pytest

from viacomplex.land import load_builtin_network
from viacomplex.landtop_cli import main, write_overlap_csv
from viacomplex.network import Network
from viacomplex.topology import (OverlapPoints, degrees, iter_overlap_blocks, iter_overlap_points,
                                 overlap_pairs, overlap_points)


def _random_network(n=60, p=0.08, seed=3):
    rng = np.random.default_rng(seed)
    links = tuple((i, j) for i in range(n) for j in range(i + 1, n) if rng.random() < p)
    return Network(tuple(f"N{i}" for i in range(n)), rng.random((n, 2)), links, "medusa")


@pytest.mark.parametrize("block_rows", [1, 7, 512])
def test_blocks_do_not_change_pairs_values_or_order(block_rows):
    net = _random_network()
    whole_p, whole_t = overlap_pairs(net)
    parts = list(iter_overlap_blocks(net, block_rows=block_rows))
    assert np.array_equal(np.concatenate([p for p, _ in parts]), whole_p)
    assert np.array_equal(np.concatenate([t for _, t in parts]), whole_t)


@pytest.mark.parametrize("compat", [False, True])
def test_streamed_csv_is_byte_identical_to_one_block(tmp_path, compat):
    net = load_builtin_network()
    a, b = tmp_path / "a.csv", tmp_path / "b.csv"
    write_overlap_csv(overlap_points(net, compat_v1=compat), a)
    write_overlap_csv(iter_overlap_points(net, compat_v1=compat, block_rows=13), b)
    assert a.read_bytes() == b.read_bytes()


def test_self_loop_in_a_directly_built_network_does_not_count():
    net = Network(("A", "B", "C"), np.zeros((3, 2)), ((0, 0), (0, 1), (1, 2)), "medusa")
    assert degrees(net).tolist() == [1, 2, 1]


def test_overlap_points_copies_and_validates():
    c, v, p = np.zeros((2, 2)), np.ones(2), np.array([[0, 1], [1, 0]])
    op = OverlapPoints(c, v, p)
    c[0, 0] = 5.0                               # the caller's array stays writeable…
    assert op.coords[0, 0] == 0.0               # …and the object holds its own copy
    with pytest.raises(ValueError):
        OverlapPoints(np.zeros((3, 2)), np.ones(2), p)


def test_layout_flag_records_v1_duplicates():
    net = load_builtin_network()
    assert overlap_points(net).ordered_pairs is False
    assert overlap_points(net, compat_v1=True).ordered_pairs is True


def test_builtin_network_loads_without_codes_table():
    net = load_builtin_network()
    assert (len(net.nodes), len(net.links)) == (180, 1175)


def test_cli_reports_counts_and_refuses_an_empty_landscape(tmp_path, monkeypatch, capsys):
    monkeypatch.chdir(tmp_path)
    (tmp_path / "loops.dat").write_text("*edges\nA A\nB B\n*nodes\nA 0 0\nB 1 1\n")
    # 0 points cannot make a landscape (Phase 3, D-34): exit 1, nothing written
    assert main(["loops.dat", "--points", "p.csv"]) == 1
    cap = capsys.readouterr()
    assert "2 nodes, 0 links" in cap.out and "at least 2 points" in cap.err
    assert not (tmp_path / "p.csv").exists() and not (tmp_path / "plot.pdf").exists()


def test_compat_v1_with_no_links_is_a_clean_error(tmp_path, monkeypatch, capsys):
    # Reported by the Phase 3 test-engineer: compat skipped the empty-set check and numpy raised.
    monkeypatch.chdir(tmp_path)
    (tmp_path / "loops.dat").write_text("*edges\nA A\n*nodes\nA 0 0\nB 1 1\n")
    assert main(["loops.dat", "--compat-v1"]) == 1
    assert "Traceback" not in capsys.readouterr().err
    assert not (tmp_path / "plot.pdf").exists()


def test_sec011_landfile_that_is_a_symlink_is_refused(tmp_path, monkeypatch):
    import os
    monkeypatch.chdir(tmp_path)
    (tmp_path / "victim.txt").write_text("PRECIOUS\n")
    os.symlink(tmp_path / "victim.txt", tmp_path / "plot.pdf")
    assert main(["gmmodel"]) == 2
    assert (tmp_path / "victim.txt").read_text() == "PRECIOUS\n"


def _star(path, leaves):
    lines = ["*edges"] + [f"hub n{i}" for i in range(leaves)]
    lines += ["*nodes", "hub 0.5 0.5"] + [f"n{i} {i / leaves:.6f} 0.1" for i in range(leaves)]
    path.write_text("\n".join(lines) + "\n")


def test_v2_005_max_points_refuses_a_quadratic_network_before_any_work(tmp_path, monkeypatch, capsys):
    monkeypatch.chdir(tmp_path)
    _star(tmp_path / "star.dat", 300)                 # 300 + C(300,2) = 45,150 possible pairs
    assert main(["star.dat", "--max-points", "1000", "--points", "p.csv"]) == 2
    assert not (tmp_path / "p.csv").exists() and not list(tmp_path.glob("*.pdf"))
    assert "--max-points" in capsys.readouterr().err
    assert main(["star.dat", "--max-points", "50000", "--points", "p.csv"]) == 0


def test_v2_005_bound_is_never_below_the_real_count():
    from viacomplex.land import load_builtin_network
    from viacomplex.topology import max_overlap_pairs, overlap_points
    net = load_builtin_network()
    assert len(overlap_points(net)) <= max_overlap_pairs(net)
