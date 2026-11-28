"""Shared fixtures for the landscape renderer (viacomplex.render) characterization suite (Phase 3).

There is no pixel oracle: DISLIN cannot be reproduced (brief Q6, D-29); a person signs off the
side-by-side figures. What IS compared against v1.0 here is code-level: the palette, rotation,
file-naming and caption rules are checked against literal transcriptions of landplot.f90
(helpers.py). The numeric grid is proven in the landdata suite.

PDF text is read with pypdf: all of it (`pdf_text`), or only the runs that lie on the page
(`visible_text`, which replaced poppler's pdftotext so the suite needs no tools beyond Python).
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

TEST_DIR = Path(__file__).resolve().parent
MODULES = TEST_DIR.parents[1]                    # …/modernized/viacomplex
LANDSUB = MODULES             # the project root (uv run finds pyproject.toml)
LANDTOP = MODULES


def pdf_text(path: Path) -> str:
    """All text in the PDF content stream (pypdf), whitespace squeezed."""
    from pypdf import PdfReader
    return " ".join(" ".join(p.extract_text() for p in PdfReader(str(path)).pages).split())


# Average glyph advance as a share of the font size, used to estimate where a text run ends. Generous
# for the serif caption font (true average ~0.45), so a run near the edge counts as running off.
_GLYPH_ADVANCE = 0.6


def visible_text(path: Path) -> str:
    """Text runs that lie inside the page box, start and estimated end, whitespace squeezed. Each
    run's position is its text matrix mapped through the current transformation matrix."""
    from pypdf import PdfReader
    kept = []
    for page in PdfReader(str(path)).pages:
        x0, y0, x1, y1 = (float(v) for v in page.mediabox)

        def visit(text, cm, tm, font, size, page_box=(x0, y0, x1, y1)):
            if not text.strip():
                return
            tx, ty = tm[4], tm[5]
            x = cm[0] * tx + cm[2] * ty + cm[4]
            y = cm[1] * tx + cm[3] * ty + cm[5]
            scale = (cm[0] ** 2 + cm[1] ** 2) ** 0.5 * (tm[0] ** 2 + tm[1] ** 2) ** 0.5
            end = x + len(text.rstrip()) * size * scale * _GLYPH_ADVANCE
            if page_box[0] <= x and end <= page_box[2] and page_box[1] <= y <= page_box[3]:
                kept.append(text)

        page.extract_text(visitor_text=visit)
    return " ".join(" ".join(kept).split())


@pytest.fixture
def landscapes():
    """Small real Landscapes (two-sample, one-sample, overlap) from viacomplex.grid."""
    from viacomplex.grid import Settings, rasterise
    rng = np.random.default_rng(0)
    xy = rng.uniform(0.05, 1, (40, 2))
    exp, ctr = rng.uniform(1, 100, 40), rng.uniform(1, 100, 40)
    s = Settings(resolution=0)
    return {
        "two_sample": rasterise(xy, (exp, ctr), s, mode="two_sample"),
        "one_sample": rasterise(xy, (exp, np.ones(40)), s, mode="one_sample"),
        "overlap": rasterise(xy, (exp / 100,), s, mode="overlap"),
    }


@pytest.fixture(autouse=True)
def _isolated_working_directory(tmp_path, monkeypatch):
    """Every test runs in its own temporary folder, so a command that writes to its default output
    (plot.pdf, stat.csv, file_rec.log) can never leave files in the source tree (verify finding,
    2026-11-28). Tests that need another folder still chdir there themselves."""
    monkeypatch.chdir(tmp_path)
