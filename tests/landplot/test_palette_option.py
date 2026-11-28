"""--palette (new in v2): v1 (default) keeps v1.0's palettes; any matplotlib colormap name may be
chosen instead. With another palette the caption names it and drops v1.0's colour words, and the
flat map draws cells with no data in a neutral grey (so the background is not read as a value).
"""

from __future__ import annotations

import matplotlib
import numpy as np
import pytest

from .conftest import pdf_text
from viacomplex.main import main
from viacomplex.render import (NO_DATA_COLOUR, PALETTE_V1, RAINBOW, TWO_STATE, Caption, caption_text,
                               crvmat_samples, draw, palette_cmap)

LAND = Caption(overlap=False, builtin_model=False)
NET = "*edges\nTP53\tBRCA1\nBRCA1\tXPC\nXPC\tATM\nATM\tTP53\n*nodes\nTP53\t0.1\t0.1\nBRCA1\t0.3\t0.8\nXPC\t0.7\t0.5\nATM\t0.9\t0.2\n"
EXPR = "ID Gene SampleA SampleB\np1\tTP53\t10\t20\np2\tBRCA1\t30\t5\np3\tXPC\t50\t60\np4\tATM\t70\t8\n"


def spy_imshow(monkeypatch):
    from matplotlib.axes import Axes
    seen = []
    real = Axes.imshow

    def spy(self, X, *a, **kw):
        seen.append((X, kw))
        return real(self, X, *a, **kw)

    monkeypatch.setattr(Axes, "imshow", spy)
    return seen


class TestColormap:
    def test_v1_is_the_v1_palettes(self):
        assert palette_cmap(PALETTE_V1, two_sample=True) is TWO_STATE
        assert palette_cmap(PALETTE_V1, two_sample=False) is RAINBOW

    @pytest.mark.parametrize("name", ["viridis", "cividis", "RdBu_r", "coolwarm", "magma"])
    def test_matplotlib_names(self, name):   # the registry hands out copies: compare by name
        assert palette_cmap(name, two_sample=True).name == matplotlib.colormaps[name].name

    def test_unknown_name_lists_suggestions(self):
        with pytest.raises(ValueError, match="viridis, cividis"):
            palette_cmap("rainbowz", two_sample=False)


class TestDraw:
    def test_default_draws_exactly_as_before(self, tmp_path, landscapes, monkeypatch):
        seen = spy_imshow(monkeypatch)
        for kind in ("two_sample", "one_sample", "overlap"):
            seen.clear()
            draw(landscapes[kind], tmp_path / f"{kind}.pdf", LAND)
            (X, kw), = seen
            assert not np.ma.isMaskedArray(X)                    # v1: no grey background
            assert np.array_equal(X, crvmat_samples(np.asarray(landscapes[kind].plotted)).T)
            assert kw["cmap"] is (TWO_STATE if kind == "two_sample" else RAINBOW)

    @pytest.mark.parametrize("kind, name", [("two_sample", "RdBu_r"), ("one_sample", "viridis"),
                                            ("overlap", "cividis")])
    def test_named_palette_reaches_the_map_with_grey_no_data(self, tmp_path, landscapes, monkeypatch,
                                                             kind, name):
        seen = spy_imshow(monkeypatch)
        draw(landscapes[kind], tmp_path / "f.pdf", LAND, palette=name)
        (X, kw), = seen
        samples = crvmat_samples(np.asarray(landscapes[kind].plotted)).T
        assert np.array_equal(np.ma.getmaskarray(X), samples == 0)   # only the no-data cells
        assert np.array_equal(X.filled(-1), np.where(samples == 0, -1, samples))
        cmap = kw["cmap"]
        assert cmap.name == matplotlib.colormaps[name].name
        assert matplotlib.colors.to_hex(cmap.get_bad()) == NO_DATA_COLOUR
        assert np.allclose(cmap(0.3), matplotlib.colormaps[name](0.3))

    def test_surface_takes_the_palette(self, tmp_path, landscapes, monkeypatch):
        from mpl_toolkits.mplot3d import Axes3D
        seen = []
        real = Axes3D.plot_surface

        def spy(self, *a, **kw):
            seen.append(kw)
            return real(self, *a, **kw)

        monkeypatch.setattr(Axes3D, "plot_surface", spy)
        draw(landscapes["one_sample"], tmp_path / "s.pdf", LAND, plot_type="3d_surface", palette="magma")
        assert seen[0]["cmap"].name == "magma"

    def test_unknown_palette_raises_and_writes_nothing(self, tmp_path, landscapes):
        with pytest.raises(ValueError):
            draw(landscapes["one_sample"], tmp_path / "f.pdf", LAND, palette="nope")
        assert not (tmp_path / "f.pdf").exists()


class TestCaption:
    def test_v1_caption_unchanged(self):
        two = Caption(overlap=False, builtin_model=False, two_sample=True)
        text = caption_text(two)
        assert "(yellow to red)" in text and "palette" not in text

    def test_other_palette_named_and_v1_colour_words_dropped(self):
        two = Caption(overlap=False, builtin_model=False, two_sample=True, palette="RdBu_r")
        text = caption_text(two)
        assert 'palette "RdBu_r"' in text
        assert "z>0.55" in text and "z<0.45" in text
        assert not any(w in text for w in ("yellow", "cyan", "green", "(red", "blue)"))

    @pytest.mark.parametrize("overlap, builtin", [(True, False), (False, True), (False, False)])
    def test_every_template_names_the_palette(self, overlap, builtin):
        assert 'palette "viridis"' in caption_text(Caption(overlap=overlap, builtin_model=builtin,
                                                           palette="viridis"))


class TestCommandLine:
    @pytest.fixture
    def files(self, tmp_path, monkeypatch):
        monkeypatch.chdir(tmp_path)
        (tmp_path / "net.dat").write_text(NET)
        (tmp_path / "expr.dat").write_text(EXPR)
        return tmp_path

    def test_land_and_landtop_take_palette(self, files):
        assert main(["land", "expr.dat", "net.dat", "--samp", "2", "--palette", "RdBu_r",
                     "--landfile", "a.pdf"]) == 0
        assert main(["landtop", "net.dat", "--zoom", "100", "--palette", "cividis", "--landfile", "b.pdf"]) == 0
        assert 'palette "RdBu_r"' in pdf_text(files / "a.pdf")
        assert 'palette "cividis"' in pdf_text(files / "b.pdf")

    def test_default_caption_has_no_palette(self, files):
        assert main(["land", "expr.dat", "net.dat", "--samp", "2", "--landfile", "a.pdf"]) == 0
        assert "palette" not in pdf_text(files / "a.pdf")

    def test_bad_palette_is_usage_error_exit_2_nothing_written(self, files, capsys):
        assert main(["land", "expr.dat", "net.dat", "--palette", "rainbowz", "--landfile", "a.pdf"]) == 2
        assert "unknown palette 'rainbowz'" in capsys.readouterr().err
        assert not (files / "a.pdf").exists()

    def test_help_mentions_palette(self, capsys):
        assert main(["land", "--help"]) == 0
        assert "--palette NAME" in capsys.readouterr().out
