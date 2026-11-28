"""Phase 3 wiring of `viacomplex-landtop`: the TO figure (viacomplex.render) drawn from the grid.

  RULE-065 --landfile (default plot.pdf), naming as in render.output_path
  RULE-039/040/042 options reach the grid, draw() and the caption; invalid = exit 2, nothing written
  RULE-070 model 1 (Topological Overlap) caption, no "build on"
  RULE-063 no session state: a land figure drawn after a landtop figure in the same process does
           not get the TO caption (v1.0's overlap flag was never reset)
  D-36     default mode: one point per pair, so k is halved (rounded up); --compat-v1 keeps k
  D-34     a network with no overlapping pair is exit 1 and writes nothing (not even --points)
"""

from __future__ import annotations

import pytest

import viacomplex.landtop_cli as landtop_cli
import viacomplex.render as render
from .helpers import medusa_text, write
from viacomplex.landtop_cli import main

NODES = [("A", 0.2, 0.2), ("B", 0.6, 0.2), ("C", 0.4, 0.6), ("D", 0.1, 0.5), ("E", 0.9, 0.9)]
EDGES = [("A", "B"), ("B", "C"), ("C", "A"), ("A", "D"), ("C", "E")]
INPUTS = {"net.dat", "loops.dat", "expr.dat"}
MAGIC = {"pdf": b"%PDF-", "eps": b"%!PS-Adobe-3.0 EPSF-3.0", "ps": b"%!PS-Adobe-3.0"}


def call(argv, fn=main) -> int:
    try:
        return int(fn(argv))
    except SystemExit as exc:
        return int(exc.code if isinstance(exc.code, int) else 2)


@pytest.fixture
def work(tmp_path, monkeypatch):
    write(tmp_path / "net.dat", medusa_text(EDGES, NODES))
    write(tmp_path / "loops.dat", medusa_text([("A", "A"), ("B", "B")], [("A", 0.1, 0.1), ("B", 0.9, 0.9)]))
    monkeypatch.chdir(tmp_path)
    return tmp_path


def outputs(d):
    return sorted(p.name for p in d.iterdir() if p.name not in INPUTS)


@pytest.fixture
def spy(monkeypatch):
    seen = {"captions": [], "draws": []}
    real_caption, real_draw = render.caption_text, landtop_cli.draw

    def caption(c):
        text = real_caption(c)
        seen["captions"].append(text)
        return text

    def draw(landscape, path, caption, **kw):
        seen["draws"].append((landscape, caption, kw))
        return real_draw(landscape, path, caption, **kw)

    monkeypatch.setattr(render, "caption_text", caption)
    monkeypatch.setattr(landtop_cli, "draw", draw)
    return seen


# ----------------------------------------------------------------------------- figure written
def test_rule065_landtop_draws_plot_pdf_by_default(work, capsys):
    assert call(["net.dat"]) == 0
    assert outputs(work) == ["plot.pdf"]
    assert (work / "plot.pdf").read_bytes().startswith(MAGIC["pdf"])
    assert "drawn to plot.pdf" in capsys.readouterr().out


def test_rule065_landtop_builtin_model_draws(work, spy):
    assert call(["--resolution", "0"]) == 0
    assert outputs(work) == ["plot.pdf"]
    (land, _, _), = spy["draws"]
    assert land.overlap and land.geometry.side == 30


@pytest.mark.parametrize("landfile, written, fmt", [
    ("top", "top.pdf", "pdf"), ("top.EPS", "top.EPS", "eps"), ("top.ps", "top.ps", "ps"), ("t.pdf", "t.pdf", "pdf"),
])
def test_rule065_landfile_naming(work, landfile, written, fmt):
    assert call(["net.dat", "--landfile", landfile]) == 0
    assert outputs(work) == [written]
    assert (work / written).read_bytes().startswith(MAGIC[fmt])


def test_figure_and_points_together(work):
    assert call(["net.dat", "--points", "to.csv", "--landfile", "f.ps"]) == 0
    assert outputs(work) == ["f.ps", "to.csv"]


# ----------------------------------------------------------------------------- options, caption, k
def test_rule039_rule070_settings_reach_caption_model1(work, spy):
    assert call(["net.dat", "--contrast", "0", "--resolution", "5", "--zoom", "100", "--smoothness", "20",
                 "--plot-type", "3d_surface", "--clockw", "90"]) == 0
    (land, caption, kw), = spy["draws"]
    assert (kw["clockw"], kw["plot_type"]) == ("90", "3d_surface")
    assert land.geometry.side == 40 and land.geometry.beta == 0.0
    text, = spy["captions"]
    assert text.startswith("Figure 1. Landscape analysis of gene/protein interaction networks.")
    assert "Topological Overlap (TO)" in text and "build on" not in text
    assert text.endswith('plot as "3d_surface", resolution "level  5", contrast "level  0", '
                         'smoothness "level 20" and zoom "level100".')


@pytest.mark.parametrize("smoothness, k_default, k_compat", [(50, 5, 9), (100, 9, 18), (0, 1, 1), (12, 1, 2)])
def test_d36_default_halves_k_compat_keeps_it(work, spy, smoothness, k_default, k_compat):
    assert call(["net.dat", "--smoothness", str(smoothness), "--resolution", "0"]) == 0
    assert call(["net.dat", "--smoothness", str(smoothness), "--resolution", "0", "--compat-v1"]) == 0
    (a, _, _), (b, _, _) = spy["draws"]
    assert (a.geometry.k, b.geometry.k) == (k_default, k_compat)


def test_rule063_land_after_landtop_in_one_process_has_no_to_caption(work, spy):
    from viacomplex.land_cli import main as land_main
    write(work / "expr.dat", "ID Gene SampleA SampleB\n" + "".join(
        f"p{i}\t{n}\t{10 + i}\t{20 - i}\n" for i, (n, _, _) in enumerate(NODES)))
    assert call(["net.dat", "--landfile", "top.pdf"]) == 0
    assert call(["land", "expr.dat", "net.dat", "--samples", "2", "--landfile", "land.pdf"], land_main) == 0
    top, land = spy["captions"]
    assert "Topological Overlap" in top
    assert "Topological Overlap" not in land
    assert land.startswith("Figure 1. Two-state landscape analysis of gene/protein interaction networks.")


# ----------------------------------------------------------------------------- nothing written on error
@pytest.mark.parametrize("bad", [["--contrast", "-0.5"], ["--resolution", "100.01"], ["--zoom", "inf"],
                                 ["--smoothness", "x"], ["--clockw", "45"], ["--plot-type", "3D_SURFACE"]])
def test_rule039_invalid_option_exit2_nothing_written(work, bad):
    assert call(["net.dat", *bad]) == 2
    assert outputs(work) == []


def test_d34_no_overlapping_pair_exit1_nothing_written(work, capsys):
    (work / "plot.pdf").write_bytes(b"OLD")
    assert call(["loops.dat", "--points", "to.csv"]) == 1
    assert outputs(work) == ["plot.pdf"] and (work / "plot.pdf").read_bytes() == b"OLD"
    assert "Nothing was written" in capsys.readouterr().err


@pytest.mark.parametrize("argv, code", [(["missing.dat"], 1), (["net.dat", "--landfile", "nodir/x.pdf"], 2),
                                        (["net.dat", "--landfile", "a.pdf", "--points", "a.pdf"], 2)])
def test_rule066_errors_write_nothing(work, argv, code):
    assert call(argv) == code
    assert outputs(work) == []
