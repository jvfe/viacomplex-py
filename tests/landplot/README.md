# Landscape renderer characterization tests (Phase 3: landplot + DISLIN)

These tests define "done" for `viacomplex.render`, the matplotlib renderer that replaces
`legacy/viacomplex/landplot.f90` and DISLIN. Each test names the `RULE-NNN` id(s), or the decision
(`d38`), that it pins.

There is no pixel oracle. DISLIN cannot be reproduced (brief Q6, D-29), and a person signs off the side-by-side figures. What is compared with v1.0 here is code-level: each rule is checked against a literal transcription of landplot.f90 in `helpers.py`.

- `legacy_palette`: the colour table v1.0 actually sets, including its setind-before-compute order.
- `legacy_rotate`: the 1-based rotation loops.
- `legacy_landfile`: v1.0's file naming, used to record what changed.
- `LEGACY_CAPTIONS` and `legacy_model`: the five LEGEN literals with whitespace squeezed, and the model choice.

The numeric grid is proven in `tests/landdata`, so this suite has no equivalence counter.

## Running

```sh
cd modernized/viacomplex   # the package root
uv run pytest -q tests/landplot                 # about 15 s
uv run pytest -q tests/landplot -k rule065      # every test that pins RULE-065
```

Requirements:

- pypdf (dev group) reads the text in a PDF's content stream.
- `visible_text` (pypdf) reads only the text inside the page box; it replaced poppler's `pdftotext`, so no tool beyond Python is needed.
- `test_cli_e2e.py` runs `land` and `landtop` as real processes with the interpreter running the tests (`python -I -m …`).

## Layout

| File | What it pins |
|---|---|
| `test_palette_rotate_naming.py` | RULE-032: 20 bands and the band edges. Indices 1 to 254 equal what v1.0 actually set; indices 0 and 255 are now defined. RULE-030: rotation against the loops and the formulas, compositions, unknown rotation raises. RULE-065: the naming table next to v1.0's result, nothing grows, and the legacy fact that `.ps` grew on every run. |
| `test_caption.py` | RULE-070: the full text of all 5 templates for all 8 flag combinations, `level<I3>` from int() of the raw setting (`level100` for contrast 100), plot type and build quoted, no `build on` in the TO caption. D-38: "ViaComplex V2.0". |
| `test_draw.py` | PDF/EPS/PS magic bytes and RULE-065 names. With `fmt`, the file is written exactly at the path. A4 page. Invalid clockw, plot type or fmt raises and writes nothing. Caption text in the PDF. RULE-063: the caption follows the landscape, not the flag. RULE-071: wrapped at 70 characters, no loss, not cut at 21 lines; the longest caption the CLI can make is fully on the page. The rotated grid and palette reach imshow; the 3D axes run 1/n..1 (RULE-031); increase/decrease labels appear only on two-sample maps. One strict xfail is a reported gap: a very long caption runs off the page. |
| `test_options.py` | `add_figure_options` and `settings_from`: RULE-039 range [0, 100] (exit 2 outside it, and for NaN, inf or text), RULE-040 and RULE-042 choices (case-sensitive), defaults, `figure_path`. |
| `test_cli_e2e.py` | `land` and `landtop` subprocesses: settings appear in the PDF caption, the TO caption appears only on landtop output, out of range gives exit 2 and no file. |

The in-process CLI figure tests live in `tests/landsub/test_figure_cli.py` and
`tests/landtop/test_figure_cli.py`.

## Adding a case

- **A caption case:** compare `caption_text(Caption(...))` with `legacy_caption(model, ...)`.
- **A figure case:** draw into `tmp_path`, then check `pdf_text(path)` (everything in the PDF) or `visible_text(path)` (only what is on the page).
- **What reaches the axes:** spy on `matplotlib.axes.Axes.imshow` or `Axes3D.plot_surface` with `monkeypatch`, as in `test_draw.py`.

The tests were shown to fail: 15 mutants of `render.py` were each killed by at least one test. They covered the palette edge, case-sensitive naming, template order, the wrap width, I3 padding, a sticky overlap flag, the 90° rotation, the 0-based 3D axis, the 100 bound, the colour map choice, the version string, `fmt` being ignored, unknown rotation, `.ps` growth and the default resolution.
