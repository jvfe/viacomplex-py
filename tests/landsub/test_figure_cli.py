"""Phase 3 wiring of `viacomplex-land land`: the figure (viacomplex.render) drawn from the grid
(viacomplex.grid).

  RULE-065 --landfile (default plot.pdf): .pdf/.eps/.ps in any case kept, anything else + .pdf,
           nothing grows between runs
  RULE-039 the four settings reach the grid and the caption; out of [0, 100] = exit 2, nothing written
  RULE-040/042 --clockw / --plot-type reach draw(); invalid values exit 2
  RULE-070 caption model: GMGN (built-in) vs user network, two-sample vs one-sample
  RULE-066 an input error (exit 1) or usage error (exit 2) writes nothing and keeps an existing figure
  D-34     a point set that cannot make a landscape is exit 1 with nothing written

The caption actually drawn is captured by wrapping viacomplex.render.caption_text; the Landscape
and options handed to draw() by wrapping viacomplex.land_cli.draw. Both still run for real.
"""

from __future__ import annotations

import pytest

import viacomplex.land_cli as land_cli
import viacomplex.render as render
from .conftest import shipped
from .helpers import expr_text, medusa_text, write
from viacomplex.land_cli import main

NODES = [("TP53", 0.1, 0.1), ("ATM", 0.9, 0.8), ("BRCA1", 0.3, 0.35), ("XPC", 0.7, 0.5)]
EDGES = [("TP53", "BRCA1"), ("BRCA1", "XPC"), ("XPC", "ATM")]
ROWS = [("p1", "TP53", 10, 20), ("p2", "BRCA1", 30, 40), ("p3", "XPC", 50, 60), ("p4", "ATM", 70, 80)]
INPUTS = {"net.dat", "expr.dat", "zero.dat", "nomatch.dat"}
MAGIC = {"pdf": b"%PDF-", "eps": b"%!PS-Adobe-3.0 EPSF-3.0", "ps": b"%!PS-Adobe-3.0"}


def call(argv) -> int:
    try:
        return int(main(argv))
    except SystemExit as exc:
        return int(exc.code if isinstance(exc.code, int) else 2)


@pytest.fixture
def work(tmp_path, monkeypatch):
    write(tmp_path / "net.dat", medusa_text(EDGES, NODES))
    write(tmp_path / "expr.dat", expr_text(ROWS))
    write(tmp_path / "zero.dat", expr_text([(p, g, 0, 0) for p, g, _, _ in ROWS]))
    write(tmp_path / "nomatch.dat", expr_text([("p1", "NOTHERE", 1, 2)]))
    monkeypatch.chdir(tmp_path)
    return tmp_path


def outputs(d):
    return sorted(p.name for p in d.iterdir() if p.name not in INPUTS)


@pytest.fixture
def spy(monkeypatch):
    """Record every caption drawn and every draw() call; both still run."""
    seen = {"captions": [], "draws": []}
    real_caption, real_draw = render.caption_text, land_cli.draw

    def caption(c):
        text = real_caption(c)
        seen["captions"].append(text)
        return text

    def draw(landscape, path, caption, **kw):
        seen["draws"].append((landscape, caption, kw))
        return real_draw(landscape, path, caption, **kw)

    monkeypatch.setattr(render, "caption_text", caption)
    monkeypatch.setattr(land_cli, "draw", draw)
    return seen


# ----------------------------------------------------------------------------- figure written
def test_rule065_land_draws_plot_pdf_by_default(work, capsys):
    assert call(["land", "expr.dat", "net.dat"]) == 0
    assert outputs(work) == ["plot.pdf"]
    assert (work / "plot.pdf").read_bytes().startswith(MAGIC["pdf"])
    assert "drawn to plot.pdf" in capsys.readouterr().out


@pytest.mark.parametrize("landfile, written, fmt", [
    ("out", "out.pdf", "pdf"), ("fig.PDF", "fig.PDF", "pdf"), ("fig.eps", "fig.eps", "eps"),
    ("fig.ps", "fig.ps", "ps"), ("FIG.EPS", "FIG.EPS", "eps"), ("fig.png", "fig.png.pdf", "pdf"),
])
def test_rule065_landfile_naming(work, landfile, written, fmt):
    assert call(["land", "expr.dat", "net.dat", "--landfile", landfile]) == 0
    assert outputs(work) == [written]
    assert (work / written).read_bytes().startswith(MAGIC[fmt])


def test_rule065_ps_name_does_not_grow_across_runs(work):
    for _ in range(2):
        assert call(["land", "expr.dat", "net.dat", "--landfile", "fig.ps"]) == 0
    assert outputs(work) == ["fig.ps"]


def test_land_figure_and_points_together(work):
    assert call(["land", "expr.dat", "net.dat", "--points", "pts.csv", "--landfile", "f.eps"]) == 0
    assert outputs(work) == ["f.eps", "pts.csv"]


def test_q4_compat_v1_also_draws(work):
    assert call(["land", "expr.dat", "net.dat", "--compat-v1"]) == 0
    assert outputs(work) == ["plot.pdf"]


# ----------------------------------------------------------------------------- options reach grid & caption
def test_rule039_rule070_settings_reach_grid_and_caption(work, spy):
    argv = ["land", "expr.dat", "net.dat", "--samples", "2", "--contrast", "75.5", "--resolution", "10",
            "--zoom", "0", "--smoothness", "100"]
    assert call(argv) == 0
    (landscape, caption, kw), = spy["draws"]
    g = landscape.geometry
    assert (g.side, g.k, g.beta) == (51, 18, pytest.approx(-0.2))
    assert g.alpha == pytest.approx(0.1 - 0.1 * 0.755)
    text, = spy["captions"]
    assert text.endswith('resolution "level 10", contrast "level 75", smoothness "level100" and zoom "level  0".')
    assert text.startswith("Figure 1. Two-state landscape analysis of gene/protein interaction networks.")


def test_rule040_rule042_clockw_plot_type_and_names_reach_draw(work, spy):
    assert call(["land", "expr.dat", "net.dat", "--clockw", "270", "--plot-type", "3d_surface",
                 "--xname", "PX", "--yname", "PY", "--zname", "PZ"]) == 0
    (_, _, kw), = spy["draws"]
    assert (kw["clockw"], kw["plot_type"], kw["names"]) == ("270", "3d_surface", ("PX", "PY", "PZ"))
    assert 'plot as "3d_surface"' in spy["captions"][0]


@pytest.mark.parametrize("samples, build, start", [
    ("1", "node", "Figure 1. Landscape analysis of gene/protein interaction networks."),
    ("2", "edge", "Figure 1. Two-state landscape analysis of gene/protein interaction networks."),
])
def test_rule070_user_network_captions(work, spy, samples, build, start):
    assert call(["land", "expr.dat", "net.dat", "--samples", samples, "--build", build]) == 0
    text, = spy["captions"]
    assert text.startswith(start) and f'build on "{build}"' in text
    assert "Topological Overlap" not in text and "GMGN" not in text


@pytest.mark.parametrize("samples, expr, start", [
    ("2", "expression_a_b.dat", "Figure 1. Two-state landscape analysis of genome maintenance gene network (GMGN) model."),
    ("1", "expression_a.dat", "Figure 1. Landscape analysis of genome maintenance gene network (GMGN) model."),
])
def test_rule070_builtin_model_captions(work, spy, samples, expr, start):
    assert call(["land", str(shipped(expr)), "--samples", samples, "--resolution", "0"]) == 0
    text, = spy["captions"]
    assert text.startswith(start) and "Castro et al." in text
    assert outputs(work) == ["plot.pdf"]


# ----------------------------------------------------------------------------- nothing written on error
@pytest.mark.parametrize("bad", [
    ["--contrast", "101"], ["--resolution", "-1"], ["--zoom", "nan"], ["--smoothness", "abc"],
    ["--contrast", "100.5"], ["--clockw", "45"], ["--clockw", "NULL"], ["--plot-type", "surface"],
])
def test_rule039_rule040_rule042_invalid_option_exit2_nothing_written(work, bad, capsys):
    assert call(["land", "expr.dat", "net.dat", *bad]) == 2
    assert outputs(work) == []
    assert "error" in capsys.readouterr().err


@pytest.mark.parametrize("argv, code", [
    (["land", "missing.dat", "net.dat"], 1),                        # unreadable input
    (["land", "nomatch.dat", "net.dat"], 1),                        # no node matched
    (["land", "zero.dat", "net.dat", "--samples", "2"], 1),         # D-34: no positive signal
    (["land", "expr.dat", "net.dat", "--landfile", "nodir/f.pdf"], 2),
    (["land", "expr.dat", "net.dat", "--landfile", "expr.dat.pdf", "--points", "expr.dat.pdf"], 2),
])
def test_rule066_d34_errors_write_nothing(work, argv, code, capsys):
    assert call(argv) == code
    assert outputs(work) == []
    assert "Nothing was written" in capsys.readouterr().err or code == 2


def test_rule066_error_keeps_existing_figure(work):
    (work / "plot.pdf").write_bytes(b"OLD")
    assert call(["land", "zero.dat", "net.dat"]) == 1
    assert (work / "plot.pdf").read_bytes() == b"OLD"
    assert outputs(work) == ["plot.pdf"]


def test_rule043_landfile_may_not_be_an_input(work):
    write(work / "net.dat.pdf", "not really a pdf")
    assert call(["land", "expr.dat", "net.dat.pdf", "--landfile", "net.dat.pdf"]) == 2
    assert (work / "net.dat.pdf").read_text() == "not really a pdf"
