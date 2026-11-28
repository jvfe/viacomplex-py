# Transformation notes: landplot + DISLIN → `viacomplex.render` (Phase 3)

- **Date:** 2026-11-27
- **Legacy:**
  - `legacy/viacomplex/landplot.f90` (732 lines): `landplot`, `landplot3d` and `plotsave` (captions).
  - `dislin.f90` (3732 lines), the DISLIN 9.2 interface module, plus the proprietary DISLIN library.
- **Target:** `../src/viacomplex/render.py` (218 lines), matplotlib 3.11.2. It writes PDF, EPS or PS.
- **Packaging:** distribution `viacomplex-landscape-plot` (D-30).
- **Wiring:** `land` and `landtop` now always draw `--landfile` (default `plot.pdf`), as v1.0 did. `--points` became optional.
- **Decisions:** `analysis/viacomplex/DECISIONS.md` D-29, D-37, D-38 and D-40.

> **Layout note (2026-11-28):** the six distributions were merged into one package, `viacomplex` (DECISIONS.md D-55). Source paths below point to `modernized/viacomplex/src/viacomplex/`; line numbers are from before later edits and are approximate.

## How equivalence was judged

- **Why no byte comparison:** pixel identity with DISLIN is impossible (brief Q6). The acceptance rule (D-29) is in two parts:
  1. **Numbers:** the grid that is drawn is proven bit-exact against v1.0. See `landdata/TRANSFORMATION_NOTES.md`.
  2. **Look:** a person signs off the side-by-side figures in `analysis/viacomplex/phase3-uat.md`, which has the 3 figure flows plus a 3D surface, v1.0 on the left and v2 on the right. **Status: awaiting sign-off.**
- **What I compared before UAT:**
  - **Orientation:** the first draft was flipped vertically, so I fixed it (`imshow(origin="lower")`; DISLIN's `crvmat` draws column 1 at the bottom).
  - **Shapes, captions and palette:** they match.
  - **Visible differences,** listed for the reviewer:
    - ~~the RAIN table vs matplotlib `jet` (one-sample and TO maps)~~ fixed 2026-11-28: v2 now uses DISLIN's exact RAIN table (see D-38);
    - ~~flat maps drawn one cell per grid point~~ fixed 2026-11-28: like v1.0's `crvmat(z,n,n,2,2)`, the flat map is drawn from (2n-1)^2 samples bilinear at half steps (`render.py` `crvmat_samples`), checked against DISLIN 9.3 itself (v1.0 bundle) on known matrices: identical colour indices on 5x5 and 11x11, 99.99% on 187x187. Cost at the largest grid (240): +0.12 s per figure, PDF +16 KB;
    - the 3D camera and z scaling;
    - fonts.

| Evidence | Result |
|---|---|
| pytest (`uv run pytest`) | **208 passed**: palette, rotations, file naming, 5 caption templates, wrapping, RULE-063, formats (magic bytes, PDF text via pypdf), 3D, options, CLI end-to-end |
| Figure CLI tests in landsub/landtop | 31 + 23 tests, including landtop then land in one process (RULE-063) |
| Canary: band-1 palette colour changed | fails |
| Test-engineer mutants | all 15 render mutants caught |

## Mapping

| Behaviour | Legacy (`landplot.f90`) | Target |
|---|---|---|
| Rotation (RULE-030) | 56–116; 3D: 365–420 | `render.py:104-115` |
| File name and format (RULE-065) | 118–148 | `render.py:118-124` |
| Two-sample palette (RULE-032) | 152–268 | `render.py:30-50` |
| increase/decrease labels | 269–277 | `render.py:127-176` |
| 2D colour map and axes (RULE-042/064) | 278–299 | `render.py:127-176` |
| 3D surface, axis 1/n..1 (RULE-031) | 351–650 | `render.py:127-176` |
| Captions (RULE-070) | `plotsave` 661–731 | `render.py:58-101` |
| Caption wrapping (RULE-071) | 300–335 | `render.py:127-176` (textwrap, font shrinks beyond 22 lines) |
| `set` options for the figure (RULE-039, 040, 042, 043) | `ViaComplex_cl.f90` | `render.py:184-218` |
| DISLIN calls (`disini`, `graf3`, `crvmat`, `surshd`, …) | `dislin.f90` | matplotlib (`imshow`, `plot_surface`, `colorbar`, `savefig`) |

## Deliberate deviations

- **RULE-063 (Q5):** the TO caption appears only on landtop figures; there is no global flag.
- **RULE-065 (Q5):** `.pdf`, `.eps` and `.ps` in any case are kept, anything else gets `.pdf`, nothing grows, and the setting isn't mutated.
- **RULE-071:** captions are never cut short. A very long caption shrinks its font (D-40).
- **RULE-030:** an unknown rotation is an error. v1.0's 3D path left the matrix undefined.
- **RULE-032:** indices 0 and 255 now get their band colour. Indices 1–254 already matched v1.0 (D-29, corrected wording).
- **D-38, look:** one-sample and TO maps use DISLIN's RAIN table, byte for byte (254 colours read from the colour bar of a DISLIN 9.2 PDF written by v1.0; `render.py` `_DISLIN_RAIN_HEX`). Until 2026-11-28 matplotlib `jet` stood in for it; `jet` runs ~0.1 hotter above 0.4, which made mid-range maps (e.g. Viscardi et al. 2021 Fig. 2B) look visibly warmer. The default 3D camera is used, the caption says "ViaComplex V2.0", and the page is A4 portrait like DISLIN's `ps4p`.
- **Atomic writes:** the figure is written to a temporary file and renamed into place, together with the other outputs (`viacomplex._cli.StagedWrite`).

**Not migrated:**
- `dislin.f90` and DISLIN itself.
- `plotexp`, which v1.0 always set to true, so the control matrix is never the plotted one.
- The `'Gene Symbol (HGNC)'` caption rename, which could never trigger.

## Legacy facts found

1. **Caption literals:**
   - They carry tab characters from the indentation of the Fortran continuation lines.
   - Model 1 has a double space ("plot as  ").
   - v1.0's caption printer squeezes runs of spaces, so `level  5` printed as `level 5`. v2 prints `level  5`, as the contract specifies.
2. **Plotter options:** v1.0 ignores bad values for them. An unknown `clockw` draws unrotated in 2D and leaves the matrix undefined in 3D.
3. **Palette:** v1.0's late `setind(i-1)` gives index m the colour of band counter m+1, which is exactly the band containing m. RULE-032's "off by one" therefore affected only indices 0 and 255. The rule card overstated it.
4. **Colour matrix extent:** in v1.0 it spans about 0–1 inside the −0.05–1.05 overlay axes. matplotlib's map fills the whole frame, which is visible in the UAT.

## Versions

matplotlib 3.11.2 (brief §2, checked 2026-11-26), NumPy 2.5.5, Python 3.15.2. pypdf 7.2.0 is used only in tests.

## Architecture review

See the landdata notes (one review covered both modules).
