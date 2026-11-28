# Transformation notes: landdata + landdata_top → `viacomplex.grid` (Phase 3)

- **Date:** 2026-11-27
- **Legacy:** `legacy/viacomplex/landdata.f90` (390 lines) and `landdata_top.f90` (265 lines). These are two near-copies of the same rasteriser; the only differences are the channels (z/exp/ctr vs TO) and the final normalisation.
- **Target:** `../src/viacomplex/grid.py` (294 lines). One rasteriser with modes `two_sample`, `one_sample` and `overlap`, as planned in brief §2.
- **Packaging:** distribution `viacomplex-landscape-grid`, in the `viacomplex` namespace (D-30).
- **Figure side:** `modernized/viacomplex/landplot/TRANSFORMATION_NOTES.md`. landdata_top's own notes file points here.
- **No approval gates** (Joao, 2026-11-27). Decisions are in `analysis/viacomplex/DECISIONS.md`: D-29 to D-41, plus D-20a/D-36 (TO maps).

> **Layout note (2026-11-28):** the six distributions were merged into one package, `viacomplex` (DECISIONS.md D-55). Source paths below point to `modernized/viacomplex/src/viacomplex/`; line numbers are from before later edits and are approximate.

## How equivalence was proven

- **Oracle:** a second instrumented v1.0 build, `viacomplex_instr_grid`. It runs v1.0's real landdata/landdata_top; only landplot/landplot3d, the routines with every DISLIN call, are stubbed to dump the grid they receive. See BASELINE.md, Phase 3.
- **Input:** the Phase 2 baseline points (the float32 values v1.0 gridded, printed exactly).

| Evidence | Result |
|---|---|
| pytest (`uv run pytest`) | **221 passed**, `equivalence cases executed: 66` |
| Compat (`compat_v1=True`) vs the 30 recorded grids | **Bit-exact** for every cell of the plotted and control matrices: `land` (1 and 2 samples) and `landtop`, at the defaults and with contrast, resolution, zoom and smoothness each at 0 and 100, plus 3D. This includes 240×240 grids |
| Compat vs 33 live synthetic oracle runs | Bit-exact. The cases cover lattice ties, a point at the last column (dropped by v1.0), k = 1 and k = 18, zero sums, one-sample mode, and small landtop networks |
| `compare.py` | **30/30 grid cases same, byte for byte** (no tolerance, no masks); 80/80 overall |
| Default mode | Differs only by the decided fixes. Each is pinned in `test_default_fixes.py` against a brute-force reference. Streamed blocks give results identical to one block, ties across blocks included |

**How bit-exactness was reached:**
- The compat path computes in float32.
- It accumulates grid positions one addition at a time, as v1.0's loops do.
- It merges points by v1.0's column sweep.
- It reproduces v1.0's k-NN selection, including its quirk: point k of the merged list is never chosen, because its distance is overwritten at the start of every cell.

**Canary breaks.** The full suite was run on each and the code restored:

| Change | Result |
|---|---|
| v1 k-NN: point k-1 excluded instead of point k | 8 failed |
| Floor test `r > alpha` → `r >= alpha` | fails (stopped at first, `-x`) |
| `z = exp/(exp+ctr)` → `ctr/(exp+ctr)` | fails (stopped at first) |

`Canary: v1.0 k-NN excluded index k → k-1 → 8 tests failed`

The test-engineer also caught all 14 grid mutants it tried.

## Mapping

| Behaviour | Legacy (`landdata.f90`) | Target |
|---|---|---|
| Settings → alpha, side, beta, k (RULE-013 to RULE-016) | 69–100 (also landdata_top) | `grid.py:72-96` |
| Grid extent, step, diagonal (RULE-017) | 102–107 | `grid.py:72-96` |
| z = exp/(exp+ctr) (RULE-018) | 109–116 | `grid.py:111-146` |
| exp/ctr normalisation to 0.05–1 (RULE-019) | 118–129 | `grid.py:149-155` |
| Coordinate scaling and centring (RULE-020) | 138–159 | `grid.py:158-166` |
| Floor mask (RULE-021) | 168–201 | `grid.py:169-180` |
| Point-set assembly (RULE-022) | 203–254 | `_assemble_v1` (compat); default: no assembly, data and floor trees with global indices (`rasterise_blocks`) |
| k-NN fill (RULE-023, Q2l) | 265–319 | `_knn_v1` (compat); `rasterise_blocks` + `_CandidateLists` (default, streamed) |
| Final normalisation, y flip, plotted channel (RULE-024, RULE-064) | 321–375; landdata_top 241–264 | `grid.py:276-294` |

### Representative behaviour side by side: v1.0's k-NN fill vs its compat reproduction

`diff -y --width=160 <(sed -n '265,319p' legacy/viacomplex/landdata.f90) <(sed -n '210,232p' ../src/viacomplex/grid.py)`

```
allocate(the_matrixout(fundo,fundo,3))                                        | def _knn_v1(pts, vals, pos, g: GridGeometry):
allocate(vetin_pos(the_n+1))                                                  |     """RULE-023 as v1.0, in 32-bit floats: per cell, the k nearest points in 
allocate(vetout(suaviz+1))                                                    |     ties to the earlier point, point index k (0-based) never chosen (its dist
quad_real=fundo                                                               |     by the diagonal), and the mean summed in selection order."""
a=0                                                                           |     t = np.float32
b=0                                                                           |     k, side, n = g.k, g.side, len(pts)
c=0                                                                           |     out = [np.empty((side, side), dtype=t) for _ in vals]
p=beta                                                                        |     block = max(1, 4_000_000 // max(n, 1))
do i=1,fundo                                                                  |     for i in range(side):
q=beta                                                                        |         a = (pos[i] - pts[:, 0]) ** 2
    do j=1,fundo                                                              |         for j0 in range(0, side, block):
    do m=1, the_n                                                             |             js = np.arange(j0, min(side, j0 + block))
        a=(p-the_matrixin(m,1))**2                                            |             d = np.sqrt(a[None, :] + (pos[js, None] - pts[None, :, 1]) ** 2) 
        b=(q-the_matrixin(m,2))**2                                            |             if k < n:
        c=(a+b)**0.5    !distância do ponto m1-m2 em relação a p-q            |                 d[:, k] = np.inf                            # …which can then
        vetin_pos(m)=c  !armazena a distância de todos os pontos em relação a |             sel = _k_smallest_stable(d, k)                  # (cells, k) in s
    enddo                                                                     |             for c, v in enumerate(vals):
    do m=1,suaviz                                                             |                 s = np.zeros(len(js), dtype=t)
        vetout(m)=suaviz+1                                                    |                 for m in range(k):
        vetin_pos(vetout(m))=gama                                             |                     s = s + v[sel[:, m]]
        do n=1,the_n                                                          |                 out[c][i, js] = s / t(k)
            do l=1,m                                                          |     return out
                if(n.eq.vetout(l))goto 2323                                   |
            enddo                                                             <
            if(vetin_pos(n).lt.vetin_pos(vetout(m)))vetout(m)=n               <
        2323 continue                                                         <
        enddo                                                                 <
    enddo                                                                     <
    s1=0                                                                      <
    s2=0                                                                      <
    s3=0                                                                      <
    do m=1,suaviz                                                             <
    s1=s1+the_matrixin(vetout(m),3)                                           <
    s2=s2+the_matrixin(vetout(m),4)                                           <
    s3=s3+the_matrixin(vetout(m),5)                                           <
    enddo                                                                     <
    the_matrixout(i,j,1)=s1/suaviz                                            <
    the_matrixout(i,j,2)=s2/suaviz                                            <
    the_matrixout(i,j,3)=s3/suaviz                                            <
    q=q+increase                                                              <
    enddo                                                                     <
p=p+increase                                                                  <
enddo                                                                         <
```

## Deliberate deviations (default mode)

- **Q2l / D-31:** an exact k-nearest mean via a KD-tree, with ties broken by input order (data points first, then floor points).
- **D-32:** every data point is used. v1.0 dropped points at or past the last grid column.
- **D-33:** the true maximum in the final normalisation. v1.0 skipped column 1 of rows 2 and above.
- **D-34, extended:** `LandscapeError` instead of a NaN figure in four cases:
  - fewer than 2 points;
  - no positive signal;
  - no positive coordinate;
  - every cell floor-only.
- **D-36:** TO maps from de-duplicated pairs use ceil(k/2).
- **D-39:** settings map to the same side and k as in v1.0, using 32-bit arithmetic for the integers.
- **Kept on purpose:** RULE-020's scaling by the largest coordinate value, not the range (D-35; medium-confidence and unreviewed).
- **Not migrated:**
  - the commented-out debug dumps;
  - the unused arrays `ncnodi`, `ncnodf` and `quad_real`;
  - the caller's arrays being changed in place. v1.0 normalised `sig_exp`/`coord` in place; v2 never mutates its inputs.

## Legacy facts found

1. **An all-zero signal** makes v1.0's whole grid NaN, floor included (0/0 in the final normalisation). Compat reproduces this, live.
2. **Point-set assembly:** a point exactly on a column x is inserted before the first floor point strictly above its y (`.lt.` at line 229). Points left of the first column come first, in input order. These two rules decide which point v1.0's k-NN can never choose.
3. **v1.0 never hit its caption limits:** its longest caption literal is 782 characters, inside the 900-character buffer, and real captions run 11–12 lines. RULE-071's 21-line cut and SEC-003's overread were never reached.
4. **Timing:** at resolution 100, v1.0's neighbour search takes about 3 minutes per grid. The default path takes under a second.

## Versions

Python 3.15.2, NumPy 2.5.5 and SciPy 1.18.1 (`cKDTree`), from the brief's target table; pytest 9.2.0. Metadata ranges are in pyproject.toml; exact versions are in `uv.lock`.

## Follow-ups

- **Phase 4:** the unified `viacomplex land|landtop` command (the settings options are in `render.add_figure_options`).
- **Large landtop networks** can give about 1e8 TO points (D-22). The KD-tree handles that, but memory for the points themselves is O(n).

## Architecture review

The architecture-critic agent reviewed grid.py, render.py and the CLI wiring. Its session was interrupted once and resumed. It confirmed the compat path, the D-39 mapping and the rotations, and found **3 HIGH** defects, all fixed (D-47):

| # | Severity | Finding | Fix | Tests |
|---|---|---|---|---|
| H1 | HIGH | The floor mask was O(side²·n): 29 s at 1e5 points, hours at landtop's 1e8 | KD-tree bounded query (strict `> alpha` kept) | 1e6 points in under 30 s (measured 1.7 s) |
| H2 | HIGH | Drawing undid D-22's memory bound: every pair held several times (>10 GB at 1e8) | `rasterise_blocks` streams point blocks; landtop feeds `iter_overlap_points`. 1.09e8 pairs: 84 s, 1.49 GB | blocks = one block, ties across blocks |
| H3 | HIGH | The 3D surface drew only 48×48 of a 240 grid (matplotlib default) | `rcount=ccount=n` | spy on `plot_surface` |
| M1 | MEDIUM | PS output on US letter, clipped | A4 paper | BoundingBox test |
| M2 | MEDIUM | `matplotlib.use("Agg")` at import; pyplot global state, figure leak | standalone `Figure`, no pyplot | backend and registry tests |
| M3 | MEDIUM | `rasterise` silently reshaped or misaligned bad input | shape, channel and finite-settings validation | yes |
| M4 | MEDIUM | An all-zero TO map was drawn blank with exit 0 | `LandscapeError`, as for land | yes |
| M5 | MEDIUM | The tie fallback built unbounded dense matrices | ball queries bounded by the tie size, one distance formula | ties-across-blocks test |
| M6 | MEDIUM | Non-OSError failures left staged temp files | discard on any exception; land reports `MemoryError` | existing CLI tests |
| M7 | MEDIUM | Overflow in the coordinate centre near 1e308 | `lo/2 + hi/2`, finite checks | yes |
| L1, L3, L6 | LOW | Misleading error for inf signals; Type 3 fonts; an unbounded pypdf pin | finite check; Type 42 fonts; `pypdf>=5,<8` | yes |

**Not applied:**
- L2 (`balanced_tree=False` is used, but not benchmarked separately).
- L4 (the ↑/↓ glyphs in EPS: left to the UAT).
- L5 (`jet` vs `turbo`: left to the UAT, D-38).
- L7, the compat path's O(side²·n) Python loops. It is documented as test-only, reachable only through the hidden `--compat-v1`.
- L6's suggestion to move `_cli`/`io` into a core distribution: Phase 4 keeps them in the base `viacomplex` distribution, which every other one depends on.

## Later amendments (approver's decisions, 2026-11-28)

- **RULE-020 reviewed: scale by the range (D-54).** Default mode scales the larger of the x and y ranges to 1 and centres the box. The landscape no longer depends on where the coordinates start; tests cover translation and scaling, and negative coordinates now work. Compat keeps v1.0's scaling by the largest value, so the 30 grids are still bit-exact. With every point inside the unit square, D-32's edge case (points past the last grid column) can no longer occur in default mode.
- **D-36 confirmed by Joao** (k halved on overlap maps) after a side-by-side comparison, `analysis/viacomplex/uat/smoothing/compare.png`.
