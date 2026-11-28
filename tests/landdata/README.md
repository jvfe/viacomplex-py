# Landscape rasteriser characterization tests (Phase 3: landdata + landdata_top)

These tests define "done" for `viacomplex.grid`, the single rasteriser that replaces
`legacy/viacomplex/landdata.f90` and `landdata_top.f90`. Each test names the `RULE-NNN` id(s)
from `analysis/viacomplex/BUSINESS_RULES.md`, or the decision (`q2l`, `d31` to `d36`), that it
pins, in its name or in a one-line comment.

- **`compat_v1=True`:** the oracle is v1.0 itself, compared bit for bit in float32.
- **Default mode:** the oracle is the decided fixes:
  - Q2l / D-31: exact k-NN mean, ties by input order, data before floor. RULE-023 was reviewed as wrong.
  - D-32: every data point is used.
  - D-33: the true maximum.
  - D-34: `LandscapeError` for unusable input.
  - D-36: `pairs_once` halves k, rounding up.
- **RULE-018** was also reviewed as wrong. Missing genes no longer reach the grid (Q2i/Q2k, Phase 2), so only the formula z = exp/(exp+ctr) and the zero-sum case (z = 0, as v1.0) are pinned.

## Running

```sh
cd modernized/viacomplex   # the package root
uv run pytest -q tests/landdata                          # whole suite (about 1.5 min; the three 240x240 baseline grids take about 60 s)
uv run pytest -q tests/landdata -k "not resolution100"   # quick run (about 20 s)
uv run pytest -q tests/landdata -k rule022               # every test that pins RULE-022
```

At the end, the session prints `equivalence cases executed: N`. N counts the tests that compared against v1.0, either the live oracle or the recorded baseline. If equivalence tests were selected and N is 0, the run fails.

## The oracle

Both binaries live in `instrumented/` in the oracle folder (`analysis/viacomplex/oracle/` in the modernization repository) and are built by `build.sh`:

- `bin/viacomplex_instr` dumps the points that v1.0 hands to landdata (`points.dat`).
- `bin/viacomplex_instr_grid` runs the real landdata and landdata_top and dumps the grid the plotter receives (`grid.dat`).

Fixtures and files:

- `conftest.py` puts that directory on `sys.path` (on first use). The `oracle` fixture wraps `instr_runner` (`run_land`, `run_landtop`, `run_grid`).
- These tests run only when the oracle is configured (`--oracle-dir`, see `tests/README.md`); without it they are deselected and the run says how many. When it is configured, a missing binary **fails** the test; it never skips. Override the paths with `VIACOMPLEX_INSTR_BIN` and `VIACOMPLEX_INSTR_GRID_BIN`.
- The recorded baseline is `tests/reference/baseline/grid/<land2|land1|landtop>_<variant>/grid.dat.gz` (30 cases). Its inputs are `tests/reference/baseline/land/{land_gm_samp2_edgenode,land_gm_samp1_edgenode,landtop_gm}/points.dat`. A missing file fails the test.

## Layout

| File | What it pins |
|---|---|
| `test_geometry.py` | RULE-013 to 017. Hand-computed alpha, side, beta, k, extent, step and diagonal, including the clamps (contrast 99/100, resolution 0/100, smoothness 0/5/100, fractional values) and the compat float32 values. Example: resolution 3.333333 gives side 37 in v1.0 but 36 in default mode. |
| `test_compat_baseline.py` | Compat against all 30 recorded grids, bit for bit (plotted and control). RULE-064: the landtop control equals the plotted grid, and type3d does not change the grid. |
| `test_compat_live.py` | Compat against the live oracle on small Medusa networks. Cases: the last-column drop and the first-column insertion (RULE-022), equal-x insertion order, k = 1 and 18, lattice ties, zero-sum z, one-sample, landtop on 3 small networks, fractional settings, contrast 100 with zoom 0, and the legacy fact that an all-zero signal gives an all-NaN grid. Every case asserts its own precondition. |
| `test_default_fixes.py` | Q2l against a brute-force reference, D-31 exact ties (data before floor, then input order), the v1.0 blind point being the nearest one, D-32, D-33, D-34 errors, and D-36. Default and compat agree wherever no fix applies. One strict xfail is a reported gap: an all-floor grid becomes NaN. |
| `test_properties.py` | z = 0.5 where exp = ctr, floor = 0 far from the data, distance exactly alpha is not floor, side × side shape, the y flip, constant values inside the network, scale invariance (RULE-020) and the D-35 shift. API: read-only arrays, inputs not mutated, unknown mode. |

`helpers.py` holds the `points.dat`/`grid.dat` parsers and literal transcriptions of landdata.f90:
`ref_normalise_coords`, `ref_positions`, `ref_floor_mask`, `ref_assemble_v1` and a brute-force
`ref_default`. They never import `viacomplex.grid`.

## Adding a case

- **A live oracle case:** in `test_compat_live.py`, write the nodes, edges and expression rows and call `run_land_case(oracle, tmp_path, nodes, edges, rows, samples, settings)` or `run_landtop_case(...)`. Then call `assert_bit_exact(grid, land)` and `equivalence.record()`. Assert the precondition that makes the case interesting, using `v1_layout`.
- **A default-mode case:** compare against `ref_default(...)`. Remember the y flip: computed column `j` is plotted column `side-1-j`.
- **Recording a new baseline variant:** run `analysis/viacomplex/oracle/instrumented/record_grid_baseline.py`, then add the variant to `VARIANTS`.

The tests were shown to fail: 14 mutants of `grid.py` were each killed by at least one test. They covered the column-1 skip, the blind index k, floor/data tie order, side rounding, the contrast clamp, D-36 rounding, the `>`/`>=` floor test, the flip, the equal-x insertion test, zero-sum z, the signal offset, the coordinate scale, the D-34 count and the last-column drop.
