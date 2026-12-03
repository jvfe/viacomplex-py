"""draw(): formats and naming (RULE-065), caption on the page (RULE-063, 070, 071), plot types
(RULE-042, 064), rotation and 3D axes reaching the plot (RULE-030, 031), palette choice (RULE-032).
"""

from __future__ import annotations

import textwrap

import numpy as np
import pytest
from pypdf import PdfReader

from .conftest import pdf_text, visible_text
from viacomplex.grid import Settings
from viacomplex.render import RAINBOW, TWO_STATE, Caption, caption_text, crvmat_samples, Style, draw, rotate

MAGIC = {"pdf": b"%PDF-", "eps": b"%!PS-Adobe-3.0 EPSF-3.0", "ps": b"%!PS-Adobe-3.0"}
LAND = Caption(overlap=False, builtin_model=True)


def outputs(d):
    return sorted(p.name for p in d.iterdir())


# ----------------------------------------------------------------------------- formats / naming
@pytest.mark.parametrize("name, written, fmt", [
    ("fig.pdf", "fig.pdf", "pdf"), ("fig.eps", "fig.eps", "eps"), ("fig.ps", "fig.ps", "ps"),
    ("fig", "fig.pdf", "pdf"), ("fig.PS", "fig.PS", "ps"), ("fig.jpg", "fig.jpg.pdf", "pdf"),
])
@pytest.mark.parametrize("plot_type", ["3d_graph", "3d_surface"])
def test_rule065_formats_written_under_rule_name(tmp_path, landscapes, name, written, fmt, plot_type):
    path = draw(landscapes["two_sample"], tmp_path / name, LAND, plot_type=plot_type)
    assert path == tmp_path / written
    assert outputs(tmp_path) == [written]
    head = path.read_bytes()[:40]
    assert head.startswith(MAGIC[fmt])
    if fmt == "ps":
        assert not head.startswith(MAGIC["eps"])


@pytest.mark.parametrize("fmt", ["pdf", "eps", "ps"])
def test_rule065_explicit_fmt_writes_exactly_at_landfile(tmp_path, landscapes, fmt):
    path = draw(landscapes["overlap"], tmp_path / ".stage.tmp", Caption(overlap=True, builtin_model=True), fmt=fmt)
    assert path == tmp_path / ".stage.tmp"
    assert outputs(tmp_path) == [".stage.tmp"]
    assert path.read_bytes().startswith(MAGIC[fmt])


def test_rule065_drawing_twice_keeps_the_name(tmp_path, landscapes):
    a = draw(landscapes["one_sample"], tmp_path / "fig.ps", LAND)
    b = draw(landscapes["one_sample"], a, LAND)
    assert a == b == tmp_path / "fig.ps" and outputs(tmp_path) == ["fig.ps"]


def test_page_is_a4_portrait_like_dislin_ps4p(tmp_path, landscapes):
    box = PdfReader(str(draw(landscapes["two_sample"], tmp_path / "f.pdf", LAND))).pages[0].mediabox
    assert float(box.width) == pytest.approx(595.4, abs=1) and float(box.height) == pytest.approx(841.7, abs=1)


# ----------------------------------------------------------------------------- invalid arguments
@pytest.mark.parametrize("kw", [dict(clockw="45"), dict(clockw="NULL"), dict(plot_type="surface"),
                                dict(plot_type="3D_GRAPH"), dict(fmt="jpg"), dict(style=Style(layout="poster")), dict(fmt="PDF")])
def test_rule030_rule042_invalid_option_raises_and_writes_nothing(tmp_path, landscapes, kw):
    with pytest.raises(ValueError):
        draw(landscapes["two_sample"], tmp_path / "fig.pdf", LAND, **kw)
    assert outputs(tmp_path) == []


# ----------------------------------------------------------------------------- caption on the page
@pytest.mark.parametrize("kind, model_words", [
    ("two_sample", "Two-state landscape analysis of genome maintenance gene network (GMGN) model."),
    ("one_sample", "Landscape analysis of genome maintenance gene network (GMGN) model."),
    ("overlap", "Topological Overlap (TO) values distributed onto the graph."),
])
def test_rule070_pdf_contains_the_caption(tmp_path, landscapes, kind, model_words):
    land = landscapes[kind]
    cap = Caption(overlap=land.overlap, builtin_model=True, settings=Settings(contrast=75, resolution=0))
    path = draw(land, tmp_path / "f.pdf", cap)
    text = pdf_text(path)
    assert model_words in text
    assert 'contrast "level 75"' in text and "ViaComplex V2.0" in text
    assert " ".join(caption_text(cap.__class__(**{**cap.__dict__, "two_sample": land.two_sample})).split()) in text


def test_rule063_land_after_landtop_has_no_to_caption(tmp_path, landscapes):
    top = draw(landscapes["overlap"], tmp_path / "top.pdf", Caption(overlap=True, builtin_model=True))
    land = draw(landscapes["two_sample"], tmp_path / "land.pdf", Caption(overlap=False, builtin_model=True))
    assert "Topological Overlap" in pdf_text(top)
    assert "Topological Overlap" not in pdf_text(land)
    assert "Two-state landscape analysis of genome maintenance" in pdf_text(land)


def test_rule063_caption_follows_the_landscape_not_the_flag(tmp_path, landscapes):
    # a stale overlap=True (v1.0's sticky global) cannot put the TO caption on a land figure,
    # and a stale two_sample flag cannot pick the wrong two-state wording
    a = pdf_text(draw(landscapes["two_sample"], tmp_path / "a.pdf", Caption(overlap=True, builtin_model=True)))
    b = pdf_text(draw(landscapes["overlap"], tmp_path / "b.pdf", Caption(overlap=False, builtin_model=True, two_sample=True)))
    c = pdf_text(draw(landscapes["one_sample"], tmp_path / "c.pdf", Caption(overlap=False, builtin_model=False, two_sample=True)))
    assert "Topological Overlap" not in a and "Two-state" in a
    assert "Topological Overlap" in b and "Two-state" not in b
    assert "Two-state" not in c and "normalized by the highest value" in c


def test_rule070_plot_type_in_caption_is_the_one_drawn(tmp_path, landscapes):
    text = pdf_text(draw(landscapes["one_sample"], tmp_path / "f.pdf", LAND, plot_type="3d_surface"))
    assert 'plot as "3d_surface"' in text


def test_rule071_caption_wrapped_at_70_without_loss(tmp_path, landscapes):
    land = landscapes["two_sample"]
    path = draw(land, tmp_path / "f.pdf", LAND)
    raw = PdfReader(str(path)).pages[0].extract_text()
    lines = raw[raw.index("Figure 1."):].splitlines()
    full = caption_text(Caption(overlap=False, builtin_model=True, two_sample=True))
    assert " ".join(l.strip() for l in lines) == full
    assert lines == textwrap.wrap(full, 70)
    assert all(len(l) <= 70 for l in lines) and len(lines) >= 10


def test_rule071_long_caption_is_not_cut_at_21_lines(tmp_path, landscapes):
    # v1.0 stopped after 21 printed lines; the port draws every word
    cap = Caption(overlap=False, builtin_model=True, build=" ".join(f"w{i}" for i in range(400)))
    text = pdf_text(draw(landscapes["two_sample"], tmp_path / "f.pdf", cap))
    assert len(textwrap.wrap(caption_text(cap), 70)) > 21
    assert "w399" in text and text.endswith('zoom "level 50".')


def test_rule071_longest_reachable_caption_is_fully_on_the_page(tmp_path, landscapes):
    # model 2, build "edgenode", every level 100, 3d_surface: the longest caption the CLI can make
    cap = Caption(overlap=False, builtin_model=True, settings=Settings(100, 100, 100, 100))
    for plot_type in ("3d_graph", "3d_surface"):
        text = visible_text(draw(landscapes["two_sample"], tmp_path / f"{plot_type}.pdf", cap, plot_type=plot_type))
        assert 'smoothness "level100" and zoom "level100".' in text, plot_type
        drawn = Caption(overlap=False, builtin_model=True, two_sample=True, plot_type=plot_type,
                        settings=cap.settings)
        assert " ".join(caption_text(drawn).split()) in text, plot_type


def test_rule071_very_long_caption_stays_on_the_page(tmp_path, landscapes):  # reported, fixed: the font shrinks
    cap = Caption(overlap=False, builtin_model=True, build=" ".join(f"w{i}" for i in range(400)))
    assert "w399" in visible_text(draw(landscapes["two_sample"], tmp_path / "f.pdf", cap))


# ----------------------------------------------------------------------------- what reaches the axes
def test_rule030_rule032_flat_map_gets_rotated_grid_and_palette(tmp_path, landscapes, monkeypatch):
    from matplotlib.axes import Axes
    seen = []
    real = Axes.imshow

    def spy(self, X, *a, **kw):
        seen.append((np.array(X), kw))
        return real(self, X, *a, **kw)

    monkeypatch.setattr(Axes, "imshow", spy)
    for kind in ("two_sample", "one_sample", "overlap"):
        land = landscapes[kind]
        for clockw in ("null", "90", "180", "270"):
            seen.clear()
            draw(land, tmp_path / f"{kind}{clockw}.pdf", LAND, clockw=clockw)
            (X, kw), = seen
            assert np.array_equal(X, crvmat_samples(rotate(np.asarray(land.plotted), clockw)).T)
            assert kw["cmap"] is (TWO_STATE if kind == "two_sample" else RAINBOW)   # RULE-032 two-sample only
            assert (kw["vmin"], kw["vmax"]) == (0.0, 1.0)


def test_one_sample_palette_is_dislin_rain_table():
    """One-sample and TO maps use DISLIN's RAIN table (indices 1-254), read byte for byte from a
    DISLIN 9.2 figure written by v1.0, not matplotlib's jet (which runs ~0.1 hotter above 0.4)."""
    from viacomplex.render import dislin_rain_colours
    c = np.rint(dislin_rain_colours() * 255).astype(int)
    assert c.shape == (254, 3)
    assert RAINBOW.N == 254
    # spot values from the DISLIN PDF's colour bar (0-based entry = DISLIN index - 1)
    assert c[0].tolist() == [34, 0, 68]        # floor: dark purple, also the map background
    assert c[30].tolist() == [0, 4, 255]
    assert c[100].tolist() == [0, 255, 238]
    assert c[140].tolist() == [26, 255, 0]
    assert c[200].tolist() == [255, 217, 0]
    assert c[253].tolist() == [255, 0, 0]      # top: bright red (jet ends dark red)
    # the values that made Fig. 2B look warmer under jet: 0.6 is green, 0.8 yellow
    r, g, b, _ = RAINBOW(0.6)
    assert g == 1.0 and r < 0.45 and b == 0.0
    r, g, b, _ = RAINBOW(0.8)
    assert r == 1.0 and g > 0.75 and b == 0.0


def test_flat_map_uses_dislin_crvmat_half_step_samples():
    """crvmat(z, n, n, 2, 2): (2n-1)^2 samples, bilinear at half steps. Expected indices were read
    from PDFs drawn by DISLIN 9.3 (v1.0 bundle) for these matrices; index = min(1+floor(254v), 254)."""
    n = 5
    z = np.array([[((i * 7 + j * 3) % n) / (n - 1) for j in range(n)] for i in range(n)])
    s = crvmat_samples(z)
    assert s.shape == (9, 9)
    assert np.array_equal(s[::2, ::2], z)
    assert s[1, 0] == (z[0, 0] + z[1, 0]) / 2
    assert s[1, 1] == z[:2, :2].mean()
    grad = crvmat_samples(np.repeat((np.arange(n) / (n - 1))[:, None], n, axis=1))
    idx = np.minimum(1 + np.floor(grad[:, 0] * 254), 254).astype(int)
    assert idx.tolist() == [1, 32, 64, 96, 128, 159, 191, 223, 254]   # DISLIN's drawn indices
    assert np.array_equal(crvmat_samples(z.T), s.T)                    # commutes with rotation


def test_rule031_rule064_surface_axes_run_1_over_n_to_1(tmp_path, landscapes, monkeypatch):
    from mpl_toolkits.mplot3d import Axes3D
    seen = []
    real = Axes3D.plot_surface

    def spy(self, X, Y, Z, *a, **kw):
        seen.append((np.array(X), np.array(Y), np.array(Z), kw))
        return real(self, X, Y, Z, *a, **kw)

    monkeypatch.setattr(Axes3D, "plot_surface", spy)
    land = landscapes["two_sample"]
    n = land.geometry.side
    draw(land, tmp_path / "s.pdf", LAND, plot_type="3d_surface", clockw="90")
    (X, Y, Z, kw), = seen
    assert np.allclose(X[:, 0], np.arange(1, n + 1) / n) and X[0, 0] == pytest.approx(1 / n) and X[-1, 0] == 1.0
    assert np.allclose(Y[0, :], np.arange(1, n + 1) / n)
    assert np.array_equal(Z, rotate(np.asarray(land.plotted), "90"))
    assert kw["cmap"] is TWO_STATE


def test_rule032_increase_decrease_labels_only_on_two_sample(tmp_path, landscapes):
    for kind in ("two_sample", "one_sample", "overlap"):
        text = pdf_text(draw(landscapes[kind], tmp_path / f"{kind}.pdf", LAND))
        assert ("increase" in text and "decrease" in text) == (kind == "two_sample"), kind


def test_axis_names_are_drawn(tmp_path, landscapes):
    text = pdf_text(draw(landscapes["one_sample"], tmp_path / "f.pdf", LAND, names=("Pos A", "Pos B", "Signal C")))
    assert all(w in text for w in ("Pos A", "Pos B", "Signal C"))


@pytest.mark.parametrize("plot_type", ["3d_graph", "3d_surface"])
@pytest.mark.parametrize("clockw", ["null", "90", "180", "270"])
def test_rule030_rule042_every_rotation_and_plot_type_draws(tmp_path, landscapes, plot_type, clockw):
    for kind, land in landscapes.items():
        p = draw(land, tmp_path / f"{kind}.pdf", LAND, clockw=clockw, plot_type=plot_type)
        assert p.read_bytes().startswith(b"%PDF-")


# ------------------------------------------------------------------ V2-002 (2026-11-28): matplotlibrc
def test_v2_002_draw_ignores_hostile_rc_settings_and_restores_them(tmp_path, landscapes):
    import matplotlib
    hostile = {"text.usetex": True, "text.latex.preamble": r"\input{/etc/passwd}",
               "ps.usedistiller": "ghostscript", "font.size": 3.0}
    with matplotlib.rc_context(hostile):
        draw(landscapes["two_sample"], tmp_path / "fig.pdf", LAND)      # no LaTeX is started
        draw(landscapes["two_sample"], tmp_path / "fig.ps", LAND)
        assert matplotlib.rcParams["text.usetex"] is True                # caller's settings restored
    assert (tmp_path / "fig.pdf").stat().st_size > 0


def test_v2_002_planted_matplotlibrc_in_working_directory_is_ignored(tmp_path):
    import subprocess
    import sys
    (tmp_path / "matplotlibrc").write_text("text.usetex: True\ntext.latex.preamble: \\input{/etc/passwd}\n"
                                           "ps.usedistiller: ghostscript\n")
    code = ("import sys, matplotlib; assert matplotlib.rcParams['text.usetex'];"
            "from viacomplex.main import main; sys.exit(main(['landtop', 'gmmodel']))")
    r = subprocess.run([sys.executable, "-c", code], cwd=tmp_path, capture_output=True, text=True, timeout=300)
    assert r.returncode == 0, r.stderr
    assert (tmp_path / "plot.pdf").exists() and "latex" not in r.stderr.lower()


def test_visible_text_keeps_on_page_runs_and_drops_off_page_ones(tmp_path):
    """The helper behind the caption checks: text off the page, or running past its right edge, is
    not 'visible' (it replaced poppler's pdftotext, which crops to the page)."""
    from matplotlib.figure import Figure
    fig = Figure(figsize=(8.27, 11.69))
    fig.text(0.1, 0.5, "inside")
    fig.text(1.2, 0.5, "rightofpage")
    fig.text(0.1, -0.2, "belowpage")
    fig.text(0.9, 0.3, "runsofftherightedgeofthepage" * 3)
    fig.savefig(tmp_path / "t.pdf")
    text = visible_text(tmp_path / "t.pdf")
    assert "inside" in text
    assert "rightofpage" not in text and "belowpage" not in text
    # like pdftotext's per-character crop, the part on the page may remain, but the end is lost
    assert "runsofftherightedgeofthepage" * 3 not in text.replace(" ", "")
    assert not text.replace(" ", "").endswith("page")
