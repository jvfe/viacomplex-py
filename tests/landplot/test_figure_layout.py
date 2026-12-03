"""Figure formats and the publication layout (new in v2): .svg/.png/.tif/.tiff besides v1.0's
.pdf/.eps/.ps; --layout figure draws the map and colour bar only, --width mm wide, with the caption
in the file's metadata; --dpi sets the resolution of raster output."""

from __future__ import annotations

import pytest
from PIL import Image
from pypdf import PdfReader

from .conftest import pdf_text
from viacomplex.main import main
from viacomplex.render import (DPI_DEFAULT, WIDTH_DEFAULT, Caption, Style, _colour_label, draw,
                               output_path)

LAND = Caption(overlap=False, builtin_model=False)
FIGURE = Style(layout="figure")
MAGIC = {"pdf": b"%PDF-", "eps": b"%!PS-Adobe-3.0 EPSF-3.0", "ps": b"%!PS-Adobe-3.0",
         "svg": b"<?xml", "png": b"\x89PNG\r\n\x1a\n", "tif": b"II*\x00", "tiff": b"II*\x00"}
NET = "*edges\nTP53\tBRCA1\nBRCA1\tXPC\nXPC\tATM\nATM\tTP53\n*nodes\nTP53\t0.1\t0.1\nBRCA1\t0.3\t0.8\nXPC\t0.7\t0.5\nATM\t0.9\t0.2\n"
EXPR = "ID Gene SampleA SampleB\np1\tTP53\t10\t20\np2\tBRCA1\t30\t5\np3\tXPC\t50\t60\np4\tATM\t70\t8\n"


def mm(points: float) -> float:
    return float(points) / 72 * 25.4


@pytest.mark.parametrize("name", ["f.svg", "f.png", "f.tif", "F.TIFF", "f.pdf", "f.eps"])
def test_new_extensions_are_kept(name):
    path, fmt = output_path(name)
    assert path.name == name and fmt == name.rsplit(".", 1)[1].lower()


@pytest.mark.parametrize("style", [Style(), FIGURE], ids=["page", "figure"])
@pytest.mark.parametrize("plot_type", ["3d_graph", "3d_surface"])
@pytest.mark.parametrize("fmt", ["pdf", "eps", "ps", "svg", "png", "tif", "tiff"])
def test_every_format_in_both_layouts(tmp_path, landscapes, fmt, plot_type, style):
    path = draw(landscapes["two_sample"], tmp_path / f"f.{fmt}", LAND, plot_type=plot_type, style=style)
    assert path == tmp_path / f"f.{fmt}"
    assert path.read_bytes().startswith(MAGIC[fmt])


class TestFigureLayout:
    @pytest.mark.parametrize("width", [WIDTH_DEFAULT, 183.0, 60.0])
    def test_pdf_has_the_requested_width(self, tmp_path, landscapes, width):
        box = PdfReader(str(draw(landscapes["one_sample"], tmp_path / "f.pdf", LAND,
                                 style=Style(layout="figure", width_mm=width)))).pages[0].mediabox
        assert mm(box.width) == pytest.approx(width, abs=0.1)
        assert mm(box.height) == pytest.approx(0.8 * width, abs=0.1)

    def test_no_caption_on_the_figure_but_in_the_metadata(self, tmp_path, landscapes):
        path = draw(landscapes["two_sample"], tmp_path / "f.pdf", LAND, style=FIGURE)
        assert "Figure 1." not in pdf_text(path)
        subject = PdfReader(str(path)).metadata["/Subject"]
        assert subject.startswith("Figure 1. Two-state landscape analysis")
        assert "increase" in pdf_text(path) and "decrease" in pdf_text(path)

    def test_page_layout_still_draws_the_caption(self, tmp_path, landscapes):
        assert "Figure 1." in pdf_text(draw(landscapes["two_sample"], tmp_path / "f.pdf", LAND))

    @pytest.mark.parametrize("dpi", [None, 600])
    def test_png_resolution_and_metadata(self, tmp_path, landscapes, dpi):
        path = draw(landscapes["one_sample"], tmp_path / "f.png", LAND, style=Style(layout="figure", dpi=dpi))
        with Image.open(path) as im:
            want = dpi or DPI_DEFAULT
            assert im.info["dpi"][0] == pytest.approx(want, abs=0.01)
            assert abs(im.size[0] - WIDTH_DEFAULT / 25.4 * want) <= 1
            assert im.info["Description"].startswith("Figure 1. Landscape analysis")

    def test_tiff_is_lzw_compressed(self, tmp_path, landscapes):
        with Image.open(draw(landscapes["overlap"], tmp_path / "f.tif", LAND, style=FIGURE)) as im:
            assert im.info["compression"] == "tiff_lzw" and im.info["dpi"][0] == pytest.approx(DPI_DEFAULT)

    def test_svg_text_stays_editable(self, tmp_path, landscapes):
        text = draw(landscapes["one_sample"], tmp_path / "f.svg", LAND, style=FIGURE).read_text()
        assert "<text" in text and "<dc:description>Figure 1." in text

    def test_page_png_is_a4_at_300_dpi(self, tmp_path, landscapes):
        with Image.open(draw(landscapes["one_sample"], tmp_path / "f.png", LAND)) as im:
            assert abs(im.size[0] - 8.27 * 300) <= 1 and abs(im.size[1] - 11.69 * 300) <= 1

    def test_colour_bar_title(self, landscapes):
        assert _colour_label(landscapes["two_sample"], "Z-axis") == "z = exp / (exp + ctr)"
        assert _colour_label(landscapes["one_sample"], "Z-axis") == "Expression (normalised)"
        assert _colour_label(landscapes["overlap"], "Z-axis") == "Topological overlap"
        assert _colour_label(landscapes["one_sample"], "log TPM") == "log TPM"


class TestCommandLine:
    @pytest.fixture
    def files(self, tmp_path, monkeypatch):
        monkeypatch.chdir(tmp_path)
        (tmp_path / "net.dat").write_text(NET)
        (tmp_path / "expr.dat").write_text(EXPR)
        return tmp_path

    def test_land_and_landtop_figure_layout(self, files):
        assert main(["land", "expr.dat", "net.dat", "--samp", "2", "--layout", "figure", "--width", "120",
                     "--font-size", "7", "--landfile", "a.pdf"]) == 0
        assert mm(PdfReader(str(files / "a.pdf")).pages[0].mediabox.width) == pytest.approx(120, abs=0.1)
        assert main(["landtop", "net.dat", "--zoom", "100", "--layout", "figure", "--dpi", "150",
                     "--landfile", "b.png"]) == 0
        with Image.open(files / "b.png") as im:
            assert abs(im.size[0] - WIDTH_DEFAULT / 25.4 * 150) <= 1

    def test_png_name_writes_a_png(self, files):
        assert main(["land", "expr.dat", "net.dat", "--landfile", "a.png"]) == 0
        assert (files / "a.png").read_bytes().startswith(MAGIC["png"]) and not (files / "a.png.pdf").exists()

    @pytest.mark.parametrize("argv, message", [
        (["--width", "89"], "--width and --font-size apply to --layout figure"),
        (["--font-size", "7"], "--width and --font-size apply to --layout figure"),
        (["--layout", "figure", "--width", "10"], "the width (mm) must be from 20 to 500"),
        (["--layout", "figure", "--font-size", "nan"], "the font size (points) must be from 4 to 30"),
        (["--dpi", "72.5"], "must be a whole number"),
        (["--dpi", "10"], "must be from 50 to 2400"),
        (["--layout", "poster"], "invalid choice: 'poster'"),
    ])
    def test_usage_errors_exit_2_and_write_nothing(self, files, capsys, argv, message):
        assert main(["land", "expr.dat", "net.dat", *argv]) == 2
        assert message in capsys.readouterr().err
        assert not (files / "plot.pdf").exists()

    @pytest.mark.parametrize("command", ["land", "landtop"])
    def test_help(self, command, capsys):
        assert main([command, "--help"]) == 0
        out = capsys.readouterr().out
        for option in ("--layout {page,figure}", "--width MM", "--font-size PT", "--dpi N", ".svg, .png"):
            assert option in out
