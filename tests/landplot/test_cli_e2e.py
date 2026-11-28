"""End to end: run `land` and `landtop` as subprocesses (`uv run` from ../landsub and ../landtop,
which resolves to the single `viacomplex` project) and read the figure they write with pypdf.

The in-process CLI tests live in tests/landsub/test_figure_cli.py and
tests/landtop/test_figure_cli.py; these few check that the options really end up in the PDF.
  RULE-039 settings reach the caption text in the PDF; out of range = exit 2, no file
  RULE-065 --landfile naming; RULE-070 caption model; RULE-063 TO caption only on landtop output
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest

from .conftest import LANDSUB, LANDTOP, pdf_text

NET = "*edges\nTP53\tBRCA1\nBRCA1\tXPC\nXPC\tATM\nATM\tTP53\n*nodes\nTP53\t0.1\t0.1\nBRCA1\t0.3\t0.8\nXPC\t0.7\t0.5\nATM\t0.9\t0.2\n"
EXPR = "ID Gene SampleA SampleB\np1\tTP53\t10\t20\np2\tBRCA1\t30\t5\np3\tXPC\t50\t60\np4\tATM\t70\t8\n"


def uv_run(project: Path, module: str, *args: str) -> subprocess.CompletedProcess:
    """Run a command module in a fresh interpreter (the one running the tests, so the installed
    package): a real process, exit code and output, with no tool beyond Python."""
    return subprocess.run([sys.executable, "-I", "-m", module, *args], cwd=project,
                          capture_output=True, text=True, timeout=300)


@pytest.fixture
def files(tmp_path):
    (tmp_path / "net.dat").write_text(NET)
    (tmp_path / "expr.dat").write_text(EXPR)
    return tmp_path


def test_rule039_rule070_land_settings_in_pdf_caption(files):
    out = files / "fig"
    r = uv_run(LANDSUB, "viacomplex.land_cli", "land", str(files / "expr.dat"), str(files / "net.dat"),
               "--samples", "2", "--contrast", "75.5", "--resolution", "0", "--smoothness", "100",
               "--landfile", str(out))
    assert r.returncode == 0, r.stderr
    pdf = files / "fig.pdf"                                   # RULE-065: no extension -> .pdf
    assert pdf.read_bytes().startswith(b"%PDF-") and not out.exists()
    text = pdf_text(pdf)
    assert "Two-state landscape analysis of gene/protein interaction networks." in text
    assert ('resolution "level 0", contrast "level 75", smoothness "level100" and zoom "level 50".'
            in text)                                          # pypdf squeezes the I3 padding
    assert "Topological Overlap" not in text and "ViaComplex V2.0" in text


def test_rule063_rule070_landtop_pdf_has_to_caption(files):
    r = uv_run(LANDTOP, "viacomplex.landtop_cli", str(files / "net.dat"), "--zoom", "100",
               "--landfile", str(files / "top.EPS"))
    assert r.returncode == 0, r.stderr
    assert (files / "top.EPS").read_bytes().startswith(b"%!PS-Adobe-3.0 EPSF-3.0")
    r = uv_run(LANDTOP, "viacomplex.landtop_cli", str(files / "net.dat"), "--zoom", "100",
               "--plot-type", "3d_surface", "--landfile", str(files / "top.pdf"))
    assert r.returncode == 0, r.stderr
    text = pdf_text(files / "top.pdf")
    assert "Topological Overlap (TO) values distributed onto the graph." in text
    assert 'plot as "3d_surface", resolution "level 25"' in text and 'zoom "level100".' in text


@pytest.mark.parametrize("project, module, pre", [
    (LANDSUB, "viacomplex.land_cli", ["land", "{expr}", "{net}"]),
    (LANDTOP, "viacomplex.landtop_cli", ["{net}"]),
])
def test_rule039_out_of_range_exit2_no_figure(files, project, module, pre):
    args = [a.format(expr=files / "expr.dat", net=files / "net.dat") for a in pre]
    r = uv_run(project, module, *args, "--resolution", "100.5", "--landfile", str(files / "x.pdf"))
    assert r.returncode == 2
    assert sorted(p.name for p in files.iterdir()) == ["expr.dat", "net.dat"]
