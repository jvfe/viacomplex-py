"""Draw a Landscape with matplotlib (replaces landplot.f90 and DISLIN; Phase 3).

Two layouts: "page" (default) is v1.0's A4 page with the caption, in PDF, EPS or PS like v1.0 (and
SVG, PNG, TIFF); "figure" (new in v2) is the map and its colour bar only, at a journal column width,
for publication.

Rules: RULE-030 (rotation), RULE-031 (3D axis 1/n..1), RULE-032 (two-sample 20-band palette, its
off-by-one fixed), RULE-042/064 (flat map or 3D surface), RULE-063 (the TO caption only on landtop
output: no session state), RULE-065 (file name: a known extension is kept, anything else gets .pdf,
nothing grows or leaks into later runs; v2 adds .svg, .png, .tif and .tiff to v1.0's .pdf/.eps/.ps), RULE-070 (caption templates), RULE-071 (caption wrapped at 70
characters, never cut short).

Pixel identity with DISLIN is impossible (brief Q6); the numeric grid is proven separately, and a
person reviews the figures side by side (analysis/viacomplex/phase3-uat.md).
"""

from __future__ import annotations

import textwrap
import warnings
from dataclasses import dataclass, replace
from pathlib import Path

import matplotlib
import mpl_toolkits.mplot3d  # noqa: F401  (registers the "3d" projection)
import numpy as np
from matplotlib.colors import ListedColormap
from matplotlib.figure import Figure

from viacomplex.grid import SCALES, Landscape, Settings

# A standalone Figure needs no pyplot and no backend switch: importing this module changes no
# process-wide matplotlib state, and nothing is registered globally, so no figure can leak.
# TrueType (Type 42) fonts instead of Type 3, which many journals reject.
_RC = {"pdf.fonttype": 42, "ps.fonttype": 42, "ps.papersize": "a4"}

def _dislin_view() -> tuple[float, float]:
    """Elevation and azimuth (degrees) of v1.0's view3d(1.7, -2.5, 15, 'user') on its
    graf3d box (x, y in 0-1, z in -1..3) scaled by axis3d(100, 100, 80)."""
    centre = np.array([0.5, 0.5, 1.0])
    eye = np.array([1.7, -2.5, 15.0])
    scale = np.array([100.0, 100.0, 80.0 / 4.0])     # box length per user unit on each axis
    v = (eye - centre) * scale
    return (float(np.degrees(np.arctan2(v[2], np.hypot(v[0], v[1])))),
            float(np.degrees(np.arctan2(v[1], v[0]))))


_DISLIN_VIEW = _dislin_view()

ROTATIONS = ("null", "90", "180", "270")
PLOT_TYPES = ("3d_graph", "3d_surface")   # RULE-042: "3d_graph" is the flat map, despite its name
FORMATS = ("pdf", "eps", "ps", "svg", "png", "tif", "tiff")
RASTER_FORMATS = ("png", "tif", "tiff")
LAYOUTS = ("page", "figure")
DPI_DEFAULT = 300          # raster output, and the map image inside a vector "figure"
WIDTH_DEFAULT = 89.0       # mm: one journal column (two columns: about 183 mm)
FONT_SIZE_DEFAULT = 8.0    # points, "figure" layout


@dataclass(frozen=True)
class Style:
    """How the figure is laid out and saved (new in v2). The defaults draw v1.0's page."""

    layout: str = "page"
    width_mm: float = WIDTH_DEFAULT       # "figure" only
    font_size: float = FONT_SIZE_DEFAULT  # "figure" only
    dpi: int | None = None                # None: DPI_DEFAULT for raster or "figure", else matplotlib's

# RULE-032: 20 bands over the 256 colour indices, dark blue → cyan → green → yellow → dark red.
# (upper index of each band, RGB). v1.0 called setind(i-1) before computing the colour, so indices
# 1–254 already got these bands; only index 0 (left undefined) and 255 (never set) were wrong.
# Here every index, 0 and 255 included, gets the band that contains it.
_BANDS = [(12, (0.096, 0, 0.32)), (25, (0.048, 0, 0.512)), (38, (0, 0, 0.704)), (51, (0, 0, 0.896)),
          (64, (0, 0.064, 1.0)), (77, (0, 0.256, 1.0)), (90, (0, 0.448, 1.0)), (102, (0, 0.64, 1.0)),
          (114, (0, 0.832, 1.0)), (126, (0, 1.0, 0.288)), (138, (0.352, 1.0, 0)), (150, (1.0, 0.896, 0)),
          (163, (1.0, 0.768, 0)), (176, (1.0, 0.64, 0)), (189, (1.0, 0.512, 0)), (202, (1.0, 0.384, 0)),
          (215, (1.0, 0.256, 0)), (228, (1.0, 0.128, 0)), (241, (1.0, 0, 0)), (255, (0.896, 0, 0))]


def two_state_colours() -> np.ndarray:
    """256 RGB rows, index i (0-based) in the band whose range covers i (v1.0 bands, in order)."""
    out, lo = [], 0
    for hi, rgb in _BANDS:
        out += [rgb] * (hi - lo + 1)
        lo = hi + 1
    return np.array(out)


TWO_STATE = ListedColormap(two_state_colours(), name="viacomplex_two_state")
# DISLIN's default "RAIN" colour table (one-sample and TO maps; v1.0 never calls setvlt, so DISLIN
# uses its default). These are the 254 colours of indices 1-254 (0 and 255 are DISLIN's black and
# white), as 0-255 RGB bytes, bottom to top: dark purple -> blue -> cyan -> green -> yellow -> red.
# Taken byte for byte from a figure DISLIN 9.2 wrote for ViaComplex V1.0 (its colour bar has one
# rectangle per index, and every colour in its map is one of them): fig2a.pdf in
# github.com/dalmolingroup/neurotransmissionevolution (analysis/plots). Values 0-1 map linearly onto
# the table (z axis 0-1, landplot.f90 graf3), as imshow does with vmin=0, vmax=1.
_DISLIN_RAIN_HEX = (
    "22004426004d2b00552f005e33006633006f3300773300803300883300913300993300a23300aa3000b12c00b82900be"
    "2500c52200cc2200d52200dd2200e62200ee1e00f21900f71500fb1100ff0d00ff0800ff0400ff0000ff0004ff0008ff"
    "000cff0010ff0014ff0018ff001cff0020ff0024ff0028ff002cff0030ff0033ff0036ff003aff003dff0040ff0044ff"
    "0048ff004cff0050ff0054ff0058ff005cff0060ff0064ff0068ff006cff0070ff0074ff0078ff007cff0080ff0084ff"
    "0088ff008cff0090ff0093ff0096ff009aff009dff00a0ff00a4ff00a8ff00acff00b0ff00b4ff00b8ff00bcff00c0ff"
    "00c4ff00c8ff00ccff00d0ff00d4ff00d8ff00dcff00e0ff00e4ff00e8ff00ecff00f0ff00f4ff00f8ff00fbff00ffff"
    "00fffc00fff800fff500fff100ffee00ffea00ffe500ffe100ffdd00ffd900ffd400ffd000ffcc00ffc800ffc300ffbf"
    "00ffbb00ffb700ffb200ffae00ffaa00ffa100ff9900ff9000ff8800ff7f00ff7700ff6e00ff6600ff5f00ff5800ff52"
    "00ff4b00ff4400ff3b00ff3300ff2a00ff2200ff1900ff1100ff0800ff0009ff0011ff001aff0022ff002bff0033ff00"
    "3cff0044ff0048ff004dff0051ff0055ff0059ff005eff0062ff0066ff0069ff006dff0070ff0074ff0077ff007bff00"
    "80ff0084ff0088ff008cff0091ff0095ff0099ff009dff00a2ff00a6ff00aaff00aeff00b3ff00b7ff00bbff00bfff00"
    "c4ff00c8ff00ccff00d0ff00d5ff00d9ff00ddff00e0ff00e4ff00e7ff00ebff00eeff00f2ff00f7ff00fbff00ffff00"
    "fffb00fff600fff200ffee00ffea00ffe500ffe100ffdd00ffd900ffd400ffd000ffcc00ffc800ffc300ffbf00ffbb00"
    "ffb800ffb400ffb100ffad00ffaa00ffa600ffa100ff9d00ff9900ff9500ff9000ff8c00ff8800ff8400ff7f00ff7b00"
    "ff7700ff7300ff6e00ff6a00ff6600ff6200ff5d00ff5900ff5500ff5100ff4c00ff4800ff4400ff4100ff3d00ff3a00"
    "ff3600ff3300ff2f00ff2a00ff2600ff2200ff1e00ff1900ff1500ff1100ff0d00ff0800ff0400ff0000"
)


def dislin_rain_colours() -> np.ndarray:
    """254 RGB rows in 0-1: DISLIN's RAIN table, indices 1-254."""
    raw = bytes.fromhex(_DISLIN_RAIN_HEX)
    return np.frombuffer(raw, dtype=np.uint8).reshape(-1, 3) / 255.0


RAINBOW = ListedColormap(dislin_rain_colours(), name="dislin_rain")

# --palette: "v1" (default) keeps v1.0's palettes, RAIN for one-sample and TO maps and the 20 bands
# for two-sample maps; any other value is the name of a matplotlib colormap (e.g. viridis, cividis,
# RdBu_r). Values always span 0-1, and two-sample maps are centred on 0.5, so diverging maps fit.
PALETTE_V1 = "v1"
PALETTE_SUGGESTIONS = ("viridis", "cividis", "magma", "RdBu_r", "coolwarm")
# With another palette, flat-map cells with no data at all (exactly 0: every neighbour is a floor
# point) are drawn in this neutral grey, so the background cannot be read as a value, e.g. as the
# strongest decrease of a diverging map. v1's palettes keep v1.0's look (their lowest band is the
# background colour).
NO_DATA_COLOUR = "#e0e0e0"


def palette_cmap(palette: str, two_sample: bool):
    """The colormap a landscape is drawn with."""
    if palette == PALETTE_V1:
        return TWO_STATE if two_sample else RAINBOW
    try:
        return matplotlib.colormaps[palette]
    except KeyError:
        raise ValueError(f"unknown palette {palette!r}: use v1 or a matplotlib colormap name, "
                         f"e.g. {', '.join(PALETTE_SUGGESTIONS)}") from None


@dataclass(frozen=True)
class Caption:
    """What the caption describes (RULE-070)."""

    overlap: bool            # landtop output
    builtin_model: bool      # GMGN model vs a user network (v1.0 `genomelog`)
    two_sample: bool = False
    plot_type: str = "3d_graph"
    build: str = "edgenode"
    settings: Settings = Settings()
    palette: str = PALETTE_V1
    signals: str = ""        # how the signals were prepared (land --log2 / --min-signal / --pseudocount)


def caption_text(c: Caption) -> str:
    """RULE-070: one of five templates, chosen by overlap, then model, then two-state."""
    s = c.settings
    opts = (f'resolution "level{int(s.resolution):3d}", contrast "level{int(s.contrast):3d}", '
            f'smoothness "level{int(s.smoothness):3d}" and zoom "level{int(s.zoom):3d}".')
    gmgn = ("Coordinates (X- and Y-axis) represent the network topology previously described "
            "(Castro et al., Nucleic Acids Res., 35(6):1859-67, 2007). ")
    net = "Coordinates (X- and Y-axis) represent normalized values of the input network topology. "
    if c.palette == PALETTE_V1:   # v1.0's text; its colour names describe v1.0's palette
        two = ("according to the data input (experiment-a vs. control-b), where z=a/(a+b), e.g., a is "
               "greater than b when z>0.55 (yellow to red), lower than b when z<0.45 (cyan to blue) and "
               "equivalent to b when 0.45<z<0.55 (green). ")
    else:                         # another palette: the thresholds without v1.0's colour names
        two = ("according to the data input (experiment-a vs. control-b), where z=a/(a+b), e.g., a is "
               "greater than b when z>0.55, lower than b when z<0.45 and equivalent to b when "
               "0.45<z<0.55. ")
    gen = (f'The landscape is generated by ViaComplex V2.0 with the following options: plot as '
           f'"{c.plot_type}", ')
    if c.palette != PALETTE_V1:
        gen += f'palette "{c.palette}", '
    if c.signals:
        gen += f'signals "{c.signals}", '
    if s.scale != "range":
        gen += f'scale "{s.scale}", '
    if c.overlap:
        return ("Figure 1. Landscape analysis of gene/protein interaction networks. " + net +
                "Color gradient (Z-axis) represents Topological Overlap (TO) values distributed onto "
                "the graph. " + gen + opts)
    gen += f'build on "{c.build}", '
    if c.builtin_model and c.two_sample:
        return ("Figure 1. Two-state landscape analysis of genome maintenance gene network (GMGN) "
                "model. " + gmgn + "The color gradient mapped onto graph (Z-axis) represents the GMGN "
                "relative functional state " + two + gen + opts)
    if c.builtin_model:
        return ("Figure 1. Landscape analysis of genome maintenance gene network (GMGN) model. " + gmgn +
                "Color gradient (Z-axis) represents the functional state mapped onto graph for the data "
                "input and normalized by the highest value of the output matrix. " + gen + opts)
    if c.two_sample:
        return ("Figure 1. Two-state landscape analysis of gene/protein interaction networks. " + net +
                "Color gradient (Z-axis) represents the relative functional state mapped onto graph " +
                two + gen + opts)
    return ("Figure 1. Landscape analysis of gene/protein interaction networks. " + net +
            "Color gradient (Z-axis) represents the functional state mapped onto the graph for the "
            "data input and normalized by the highest value of the output matrix. " + gen + opts)


def rotate(m: np.ndarray, clockw: str) -> np.ndarray:
    """RULE-030: T(j, n+1-i) = M(i,j) for 90; T(n+1-i, n+1-j) for 180; T(n+1-j, i) for 270.
    v1.0's 3D path left the matrix undefined for unknown values; here they are an error."""
    if clockw == "null":
        return m.copy()
    if clockw == "90":
        return m.T[:, ::-1].copy()
    if clockw == "180":
        return m[::-1, ::-1].copy()
    if clockw == "270":
        return m.T[::-1, :].copy()
    raise ValueError(f"clockw must be one of {', '.join(ROTATIONS)}")


def crvmat_samples(m: np.ndarray) -> np.ndarray:
    """What v1.0's crvmat(zmat, n, n, 2, 2) (landplot.f90:285) colours on the flat map: the matrix
    interpolated at every half step, so (2n-1) x (2n-1) samples. A sample on a grid point keeps its
    value, one between two points takes their mean, and one between four takes the mean of the
    four (bilinear). Checked against DISLIN itself (libdislin 9.3 from the v1.0 bundle, called with
    known matrices): every drawn colour index matched on 5x5 and 11x11 matrices, 99.99% on 187x187
    (the rest are float ties at a colour-band edge)."""
    m = np.asarray(m, dtype=float)
    n0, n1 = m.shape
    out = np.empty((2 * n0 - 1, 2 * n1 - 1))
    out[::2, ::2] = m
    out[1::2, ::2] = (m[:-1] + m[1:]) / 2
    out[:, 1::2] = (out[:, :-2:2] + out[:, 2::2]) / 2
    return out


def output_path(landfile: str | Path) -> tuple[Path, str]:
    """RULE-065 fixed: a name ending in one of FORMATS (any case) is kept; anything else gets .pdf added."""
    p = Path(landfile)
    ext = p.suffix.lower().lstrip(".")
    if ext in FORMATS:
        return p, ext
    return p.with_name(p.name + ".pdf"), "pdf"


def draw(landscape: Landscape, landfile: str | Path, caption: Caption, *, clockw: str = "null",
         plot_type: str = "3d_graph", names: tuple[str, str, str] = ("X-axis", "Y-axis", "Z-axis"),
         fmt: str | None = None, palette: str = PALETTE_V1, style: Style = Style()) -> Path:
    """Draw and save; returns the path written. `palette`: see palette_cmap; `style`: layout, size, dpi. Without `fmt` the name follows RULE-065
    (output_path); with `fmt` the file is written exactly at `landfile` in that format (used to
    stage the figure in a temporary file before it replaces the target).

    Security (V2-002): the figure is drawn from matplotlib's built-in defaults, never from a
    matplotlibrc found in the working directory or elsewhere, so a planted file cannot turn on
    LaTeX (`text.usetex`), a distiller, or any other setting. The process settings are restored."""
    with matplotlib.rc_context():
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", matplotlib.MatplotlibDeprecationWarning)
            matplotlib.rcdefaults()
        matplotlib.rcParams.update(_RC)
        return _draw(landscape, landfile, caption, clockw=clockw, plot_type=plot_type, names=names, fmt=fmt,
                     palette=palette, style=style)


def _draw(landscape: Landscape, landfile: str | Path, caption: Caption, *, clockw: str,
          plot_type: str, names: tuple[str, str, str], fmt: str | None, palette: str,
          style: Style = Style()) -> Path:
    if style.layout not in LAYOUTS:
        raise ValueError(f"layout must be one of {', '.join(LAYOUTS)}")
    if plot_type not in PLOT_TYPES:
        raise ValueError(f"plot type must be one of {', '.join(PLOT_TYPES)}")
    if fmt is None:
        path, fmt = output_path(landfile)
    else:
        if fmt not in FORMATS:
            raise ValueError(f"format must be one of {', '.join(FORMATS)}")
        path = Path(landfile)
    if style.layout == "figure":
        return _draw_figure(landscape, path, fmt, caption, clockw=clockw, plot_type=plot_type,
                            names=names, palette=palette, style=style)
    grid = rotate(np.asarray(landscape.plotted), clockw)
    n = grid.shape[0]
    cmap = palette_cmap(palette, landscape.two_sample)
    fig = Figure(figsize=(8.27, 11.69))   # A4 portrait, like DISLIN's 'ps4p' page
    if plot_type == "3d_graph":
        ax = fig.add_axes([0.18, 0.42, 0.6, 0.42])
        # grid[i, j]: i along x, j along y. The rasteriser flips j (RULE-024) and DISLIN's crvmat
        # then draws column 1 at the bottom; origin="lower" does the same, so the figure has
        # v1.0's orientation (checked side by side, analysis/viacomplex/phase3-uat.md).
        # crvmat_samples: v1.0's 2x2 interpolated cells (the smoother look of DISLIN's map)
        samples = crvmat_samples(grid)
        if palette != PALETTE_V1:   # no-data background in neutral grey (NO_DATA_COLOUR)
            samples = np.ma.masked_equal(samples, 0.0)
            cmap = cmap.with_extremes(bad=NO_DATA_COLOUR)
        im = ax.imshow(samples.T, origin="lower", cmap=cmap, vmin=0.0, vmax=1.0,
                       extent=(-0.05, 1.05, -0.05, 1.05), interpolation="nearest")
        ax.set_xticks(np.arange(0, 1.01, 0.2))
        ax.set_yticks(np.arange(0, 1.01, 0.2))
        cb = fig.colorbar(im, ax=ax, ticks=np.arange(0, 1.01, 0.2), fraction=0.046, pad=0.04)
    else:
        # v1.0's DISLIN view (landplot.f90:563-581), so the relief reads like the original:
        # axis3d(100,100,80) box, graf3d z axis from -1 to 3 (the 0-1 data use a quarter of the
        # height), view3d(1.7, -2.5, 15) in user coordinates = elevation ~41 deg, azimuth ~-68 deg,
        # colour bar horizontal under the plot with "decrease <- -> increase" (UAT feedback, D-50).
        ax = fig.add_axes([0.05, 0.42, 0.9, 0.5], projection="3d")
        axis = (np.arange(1, n + 1)) / n                     # RULE-031
        gx, gy = np.meshgrid(axis, axis, indexing="ij")
        # every row and column: matplotlib's default (50) would silently skip most of a 240 grid
        surf = ax.plot_surface(gx, gy, grid, cmap=cmap, vmin=0.0, vmax=1.0, linewidth=0,
                               rcount=n, ccount=n, antialiased=False, shade=True, edgecolor="none")
        ax.set_box_aspect((1.0, 1.0, 0.8))
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.set_zlim(-1, 3)
        ax.set_xticks(np.arange(0, 1.01, 0.2))
        ax.set_yticks(np.arange(0, 1.01, 0.2))
        ax.set_zticks(np.arange(-1, 3.01, 1.0))
        elev, azim = _DISLIN_VIEW
        ax.view_init(elev=elev, azim=azim)
        ax.set_zlabel(names[2], fontweight="bold")
        cax = fig.add_axes([0.3, 0.405, 0.4, 0.012])
        cb = fig.colorbar(surf, cax=cax, orientation="horizontal", ticks=np.arange(0, 1.01, 0.2))
    ax.set_xlabel(names[0], fontweight="bold")
    ax.set_ylabel(names[1], fontweight="bold")
    if plot_type == "3d_graph":
        cb.set_label(names[2], fontweight="bold")
    if landscape.two_sample and plot_type == "3d_graph":
        cb.ax.text(3.2, 0.75, "increase ↑", rotation=90, transform=cb.ax.transAxes, va="center")
        cb.ax.text(3.2, 0.25, "decrease ↓", rotation=90, transform=cb.ax.transAxes, va="center")
    elif landscape.two_sample:
        cb.ax.text(0.0, -2.6, "← decrease", transform=cb.ax.transAxes, ha="left", va="top")
        cb.ax.text(1.0, -2.6, "increase →", transform=cb.ax.transAxes, ha="right", va="top")
    lines = textwrap.wrap(caption_text(_with(caption, landscape, plot_type, palette)), 70)
    size = 10 if len(lines) <= 22 else max(4.0, 10 * 22 / len(lines))   # keep it on the page (RULE-071)
    fig.text(0.1, 0.36, "\n".join(lines), va="top", family="serif", fontsize=size)
    with matplotlib.rc_context(_RC), warnings.catch_warnings():
        # PS/EPS cannot store transparency; the surface is opaque anyway (review L4)
        warnings.filterwarnings("ignore", message="The PostScript backend does not support transparency")
        dpi = style.dpi or (DPI_DEFAULT if fmt in RASTER_FORMATS else "figure")
        fig.savefig(path, format=fmt, dpi=dpi, **({"papertype": "a4"} if fmt == "ps" else {}),
                    **_tiff_options(fmt))
    return path


def _tiff_options(fmt: str) -> dict:
    return {"pil_kwargs": {"compression": "tiff_lzw"}} if fmt in ("tif", "tiff") else {}


def _metadata(fmt: str, caption: str) -> dict:
    """The caption travels in the file's metadata ("figure" layout, which draws no caption)."""
    from viacomplex import __version__
    creator = f"ViaComplex {__version__}"
    if fmt == "pdf":
        return {"metadata": {"Creator": creator, "Subject": caption}}
    if fmt == "svg":
        return {"metadata": {"Creator": creator, "Description": caption}}
    if fmt == "png":
        return {"metadata": {"Software": creator, "Description": caption}}
    if fmt in ("eps", "ps"):
        return {"metadata": {"Creator": creator}}
    return {}   # TIFF: matplotlib writes no text metadata


def _colour_label(landscape: Landscape, zname: str) -> str:
    """The colour bar's title in the "figure" layout: --zname if it was changed, else what is mapped."""
    if zname != "Z-axis":
        return zname
    if landscape.overlap:
        return "Topological overlap"
    return "z = exp / (exp + ctr)" if landscape.two_sample else "Expression (normalised)"


def _draw_figure(landscape: Landscape, path: Path, fmt: str, caption: Caption, *, clockw: str,
                 plot_type: str, names: tuple[str, str, str], palette: str, style: Style) -> Path:
    """The "figure" layout: the map (or surface) and its colour bar only, `style.width_mm` wide, text
    at `style.font_size`. Network coordinates are a layout, not a measurement, so the map has no x/y
    ticks. The caption is stored in the file's metadata instead of being drawn."""
    grid = rotate(np.asarray(landscape.plotted), clockw)
    n = grid.shape[0]
    cmap = palette_cmap(palette, landscape.two_sample)
    matplotlib.rcParams.update({"font.size": style.font_size, "axes.linewidth": 0.6, "svg.fonttype": "none",
                                "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                                "xtick.major.size": 2.5, "ytick.major.size": 2.5})
    w = style.width_mm / 25.4
    h = 0.8 * w
    fig = Figure(figsize=(w, h))
    label = _colour_label(landscape, names[2])
    ticks = np.arange(0, 1.01, 0.2)
    if plot_type == "3d_graph":
        m = 0.02 * w                     # margin, inches
        side = h - 2 * m                 # the square map
        ax = fig.add_axes([m / w, m / h, side / w, side / h])
        samples = crvmat_samples(grid)
        if palette != PALETTE_V1:
            samples = np.ma.masked_equal(samples, 0.0)
            cmap = cmap.with_extremes(bad=NO_DATA_COLOUR)
        im = ax.imshow(samples.T, origin="lower", cmap=cmap, vmin=0.0, vmax=1.0,
                       extent=(-0.05, 1.05, -0.05, 1.05), interpolation="nearest")
        ax.set_xticks([])
        ax.set_yticks([])
        cax = fig.add_axes([(m + side + 0.03 * w) / w, (m + 0.14 * side) / h, 0.035, 0.72 * side / h])
        cb = fig.colorbar(im, cax=cax, ticks=ticks)
        cb.set_label(label)
        if landscape.two_sample:
            cax.text(0.0, 1.06, "increase", transform=cax.transAxes, ha="left", va="bottom")
            cax.text(0.0, -0.06, "decrease", transform=cax.transAxes, ha="left", va="top")
    else:
        ax = fig.add_axes([-0.08, 0.2, 1.16, 0.86], projection="3d")
        axis = np.arange(1, n + 1) / n
        gx, gy = np.meshgrid(axis, axis, indexing="ij")
        surf = ax.plot_surface(gx, gy, grid, cmap=cmap, vmin=0.0, vmax=1.0, linewidth=0,
                               rcount=n, ccount=n, antialiased=False, shade=True, edgecolor="none")
        ax.set_box_aspect((1.0, 1.0, 0.8))
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.set_zlim(-1, 3)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_zticks([])
        elev, azim = _DISLIN_VIEW
        ax.view_init(elev=elev, azim=azim)
        cax = fig.add_axes([0.25, 0.17, 0.5, 0.03])
        cb = fig.colorbar(surf, cax=cax, orientation="horizontal", ticks=ticks)
        cb.set_label(label)
        if landscape.two_sample:
            cax.text(-0.03, 0.5, "decrease", transform=cax.transAxes, ha="right", va="center")
            cax.text(1.03, 0.5, "increase", transform=cax.transAxes, ha="left", va="center")
    cb.outline.set_linewidth(0.6)
    text = caption_text(_with(caption, landscape, plot_type, palette))
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="The PostScript backend does not support transparency")
        fig.savefig(path, format=fmt, dpi=style.dpi or DPI_DEFAULT, **_metadata(fmt, text),
                    **_tiff_options(fmt))
    return path


def _with(c: Caption, landscape: Landscape, plot_type: str, palette: str = PALETTE_V1) -> Caption:
    """The caption follows the landscape actually drawn, never a remembered flag (RULE-063)."""
    return replace(c, overlap=landscape.overlap, two_sample=landscape.two_sample, plot_type=plot_type,
                   palette=palette)


# --------------------------------------------------------------------------- command-line options
def _setting(text: str) -> float:
    """RULE-039: a real number in [0, 100]."""
    import argparse
    try:
        value = float(text)
    except ValueError:
        raise argparse.ArgumentTypeError(f"must be a number from 0 to 100, got {text!r}") from None
    if not 0.0 <= value <= 100.0:   # NaN fails this too
        raise argparse.ArgumentTypeError(f"must be from 0 to 100, got {text!r}")
    return value


def _palette(text: str) -> str:
    """--palette: v1 or a registered matplotlib colormap name (exit 2 otherwise)."""
    import argparse
    try:
        palette_cmap(text, two_sample=False)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(str(exc)) from None
    return text


def _number(text: str, lo: float, hi: float, what: str) -> float:
    import argparse
    try:
        value = float(text)
    except ValueError:
        raise argparse.ArgumentTypeError(f"must be a number, got {text!r}") from None
    if not lo <= value <= hi:   # NaN fails this too
        raise argparse.ArgumentTypeError(f"{what} must be from {lo:g} to {hi:g}, got {text!r}")
    return value


def _width(text: str) -> float:
    return _number(text, 20, 500, "the width (mm)")


def _font_size(text: str) -> float:
    return _number(text, 4, 30, "the font size (points)")


def _dpi(text: str) -> int:
    import argparse
    try:
        value = int(text)
    except ValueError:
        raise argparse.ArgumentTypeError(f"must be a whole number, got {text!r}") from None
    if not 50 <= value <= 2400:
        raise argparse.ArgumentTypeError(f"must be from 50 to 2400, got {value}")
    return value


def add_figure_options(parser) -> None:
    """The landscape figure options shared by `land` and `landtop` (v1.0's `set` settings)."""
    g = parser.add_argument_group("landscape figure")
    g.add_argument("--landfile", default="plot.pdf",
                   help="figure file: .pdf, .eps, .ps, .svg, .png, .tif or .tiff; any other name gets "
                        ".pdf added (default plot.pdf)")
    g.add_argument("--layout", choices=LAYOUTS, default="page",
                   help="page: v1.0's A4 page with the caption (default); figure: the map and colour "
                        "bar only, --width wide, for publication")
    g.add_argument("--width", type=_width, metavar="MM",
                   help=f"figure width in mm, with --layout figure (default {WIDTH_DEFAULT:g}: one "
                        f"journal column; about 183 for two)")
    g.add_argument("--font-size", type=_font_size, metavar="PT",
                   help=f"text size in points, with --layout figure (default {FONT_SIZE_DEFAULT:g})")
    g.add_argument("--dpi", type=_dpi, metavar="N",
                   help=f"resolution of PNG and TIFF files, and of the map image in a vector figure "
                        f"(default {DPI_DEFAULT})")
    defaults = Settings()
    for name in ("contrast", "resolution", "zoom", "smoothness"):
        g.add_argument(f"--{name}", type=_setting, default=getattr(defaults, name),
                       help=f"0-100 (default {getattr(defaults, name):g})")
    g.add_argument("--scale", choices=SCALES, default="range",
                   help="coordinate scaling: range (default) fits every network to the frame; v1 "
                        "divides by the largest coordinate like v1.0, so a network keeps its size "
                        "relative to the origin of its layout")
    g.add_argument("--plot-type", "--type3d", dest="plot_type", choices=PLOT_TYPES, default="3d_graph",   # v1.0 `set type3d`
                   help="3d_graph: flat colour map; 3d_surface: shaded 3D surface (default 3d_graph)")
    g.add_argument("--clockw", choices=ROTATIONS, default="null", help="rotate the map (default null)")
    g.add_argument("--palette", type=_palette, default=PALETTE_V1, metavar="NAME",
                   help="colour palette: v1 (default: v1.0's palettes) or a matplotlib colormap name; "
                        "e.g. viridis or cividis (colour-blind safe), RdBu_r or coolwarm (diverging, "
                        "for two-sample maps)")
    for axis, default in (("xname", "X-axis"), ("yname", "Y-axis"), ("zname", "Z-axis")):
        g.add_argument(f"--{axis}", default=default, help=f"axis title (default {default})")


def settings_from(args) -> Settings:
    return Settings(contrast=args.contrast, resolution=args.resolution, zoom=args.zoom,
                    smoothness=args.smoothness, scale=args.scale)


def style_from(args) -> Style:
    """The figure's Style from the command line; --width and --font-size need --layout figure."""
    if args.layout != "figure" and (args.width is not None or args.font_size is not None):
        from viacomplex._cli import UsageError
        raise UsageError("--width and --font-size apply to --layout figure (the page layout is v1.0's A4 page)")
    return Style(layout=args.layout,
                 width_mm=WIDTH_DEFAULT if args.width is None else args.width,
                 font_size=FONT_SIZE_DEFAULT if args.font_size is None else args.font_size,
                 dpi=args.dpi)


def figure_path(args) -> Path:
    return output_path(args.landfile)[0]
