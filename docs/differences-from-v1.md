# Differences from ViaComplex V1.0

ViaComplex 2 is a Python rewrite of ViaComplex V1.0 (2009, Fortran with the DISLIN library). It reads
the same input files and writes the same report layout, so v1.0 users can keep their data. This page
lists everything that changed: how v1.0's interactive settings map to command options, what was
removed, and every intended change in results or behaviour (mostly fixes of v1.0 defects).

The decisions behind each change are recorded in the modernization brief (§7) and
`analysis/viacomplex/DECISIONS.md`; the per-module proofs of equivalence are in
[`modernization/`](modernization/).

## Settings: v1.0's `set` → command options

v1.0 was an interactive prompt (`ViaComplex > set nboot 20000`, then `stat file.dat`). Every `set` parameter is now an option of the command that uses it, with the same name, default and range.

| v1.0 `set` | Option | Commands | Default | Allowed |
|---|---|---|---|---|
| nboot | `--nboot` | stat | 5000 | integers 1000–100000 |
| fdrcut | `--fdrcut` | stat | 0.05 | 0–1 |
| idmode | `--idmode` | stat, land (built-in model only; ignored with a user network) | symbol | symbol, unigene, uniprot, refseq, entrez, emblpeptide, emblgene |
| statfile | `--statfile` | stat | stat.csv | any path except an input file or an `.ini` |
| samp | `--samp` / `--samples` | land | 1 | 1, 2 |
| build | `--build` | land | edgenode | node, edge, edgenode |
| contrast, zoom, smoothness | same names | land, landtop | 50 | 0–100 |
| resolution | `--resolution` | land, landtop | 25 | 0–100 |
| clockw | `--clockw` | land, landtop | null | null, 90, 180, 270 |
| type3d | `--type3d` / `--plot-type` | land, landtop | 3d_graph | 3d_graph (flat map), 3d_surface |
| landfile | `--landfile` | land, landtop | plot.pdf | `.pdf`, `.eps`, `.ps` (any case); any other name has `.pdf` appended (`out.png` becomes `out.png.pdf`) |
| xname, yname, zname | same names | land, landtop | X-axis, Y-axis, Z-axis | any text |
| gmmodel | `landtop gmmodel` or no network | landtop | built-in model | n/a |

**New options:**
- `stat --seed N` makes the bootstrap reproducible; the seed used is written into `stat.csv`.
- `land` and `landtop` take `--points out.csv` to also write the landscape points.
- `land --record-log PATH` sets where nodes without data are listed (default `file_rec.log`).

**Gone:**
- the interactive prompt, `set default`, `ls` and `exit` (brief Q7, Q8);
- the startup check that the reference `.ini` files exist in the current directory, because they now ship inside the package.

## Intended differences

These are decided in the modernization brief (§7) and `analysis/viacomplex/DECISIONS.md`. A hidden `--compat-v1` flag reproduces v1.0's results; it exists only for the equivalence tests and also turns off the spreadsheet-formula escaping of `stat.csv`, so don't use it on files you didn't make.

**stat:**
- **Undefined values:** a group with zero total signal, or with ≤ 1 matched gene for diversity, gets `NA` instead of a NaN that v1.0 then flagged as significant `*`.
- **Bootstrap:**
  - it is seeded and reproducible;
  - it draws genes (per-gene probe means) uniformly from every gene on the array, where v1.0 drew probe rows with half weight at the file ends;
  - p-values count only the draws whose statistic is defined (a draw with a zero total is no evidence either way): p = (draws above + 1)/(defined draws + 1), so p is never 0, and it is NA if fewer than 100 draws are defined.
  - On real data this makes p-values noticeably more extreme. See `analysis/viacomplex/phase1-diff.md`.
- **FDR:** Benjamini–Hochberg step-up over the groups with defined values: on the upper-tail p for `*`, and on a separate lower-tail p (draws below the observed value) for `#`. v1.0 compared each row with its own rank's threshold, which was not monotone, and used 1 − p for decreases. The P-Value column shows the upper-tail p; a glossary line in `stat.csv` explains `#`.
- **Negative signals are rejected** (N_alpha and diversity treat signals as amounts).
- **Duplicate (group, gene) rows count once.**
- **Ensembl idmodes:** they use their own gene-set lists; v1.0 silently used the symbol list. An unknown idmode is an error.
- **Group names:** case-insensitive and never cut to 40 characters.

**land / landtop:**
- **Unmatched nodes:** nodes without expression data, and their links, are left out of the landscape; v1.0 plotted them as the strongest "decrease". They are still listed in `file_rec.log`.
- **Network formats:** `land` reads Pajek networks (v1.0's help text said it did, but it didn't).
- **`--palette`** (new): `land` and `landtop` can draw with any matplotlib colormap; the default, `v1`, keeps v1.0's palettes. With another palette, cells with no data are drawn in light grey and the caption names the palette instead of v1.0's colour words.
- **Edge tables** (new): `land` and `landtop` also read a plain table with one link per row and both genes' coordinates (`gene_a gene_b gene_a_x gene_a_y gene_b_x gene_b_y`, header optional). See [File formats](file-formats.md).
- **Built-in model join:** the model is joined to its gene table by ID, with validation. v1.0 joined them by row position.
- **Topological overlap:** each node pair is one landscape point instead of two. TO maps then use half the neighbours (rounded up), so they keep v1.0's smoothing.
- **Coordinates are scaled by the larger of the x and y ranges** and centred, so a network fills the plot the same way wherever its coordinates start (v1.0 divided by the largest coordinate value). Negative coordinates work.
- **Negative signals are rejected.**
- **Grid:**
  - an exact k-nearest-neighbour mean (v1.0 could never use one particular point);
  - no data points dropped at the grid edge;
  - correct maxima in the final normalisation.
- **Errors instead of NaN figures:** inputs that cannot make a landscape stop with a clear message, where v1.0 drew NaN figures.
- **Captions:** the topological-overlap caption appears only on `landtop` figures (v1.0's flag leaked into later `land` figures). Captions are never truncated, and say V2.0.
- **File names:** `.ps` names no longer grow, and the name setting is not changed by a run.
- **Received folders are safe to run in:** figures ignore any `matplotlibrc` (matplotlib's built-in defaults are used); an output whose path goes through a symbolic link (the file or a folder), or that exists as a FIFO or device, is refused; a file being replaced keeps its permissions but never setuid/setgid or more than your umask allows; names with control characters or `"` are rejected; `landtop` refuses a network that could give more than `--max-points` (default 10,000,000) points.
- **Spreadsheet safety:** in `stat.csv`, names that a spreadsheet would run as a formula (starting with `=`, `+`, `-`, `@`) are prefixed with `'`, and a `;` in a name or label (the report's separator) is rejected at input.
- **Report title:** `stat.csv` says `ViaComplex V.2.0`, so v1.0 and v2 reports can be told apart. The p-values differ by design.
- **Figures** are drawn with matplotlib, not DISLIN. What matches v1.0: the page (A4 portrait), orientation, captions, the two-sample 20-band palette, DISLIN's RAIN colour table for one-sample and topological-overlap maps (byte for byte), and the flat map's 2x2 interpolated cells (DISLIN's `crvmat`, checked against DISLIN itself). What still differs: fonts, the 3D surface's camera and shading, and the network's size in the frame (it follows the coordinate scaling above; `--zoom 100` comes close to v1.0's framing for networks laid out around the origin). See the UAT in `analysis/viacomplex/phase3-uat.md`.

**Expression input (stat and land, new):**
- **Columns by name:** `--exp` and `--ctr` read the named header columns of any table (a gene × samples matrix from RNA-seq, R or pandas), averaging replicates; `--gene-col` names the gene column. Without them v1.0's layout is read as before, with a warning when the header has more than four columns.
- **`--log2`** converts log2 values to amounts. Without it, data that look log-scaled get a warning.
- **`--min-signal` and `--pseudocount`** (off by default) handle low counts; whatever was used is recorded in `stat.csv` and the caption. See [File formats](file-formats.md).

**Figures and inputs (new):**
- **Figure formats:** `.svg`, `.png`, `.tif` and `.tiff` besides v1.0's `.pdf`, `.eps` and `.ps` (v1.0 added `.pdf` to such names). PNG and TIFF use `--dpi` (default 300).
- **`--layout figure`:** the map and colour bar only, `--width` mm wide with text at `--font-size`, for publication; the caption goes into the file's metadata. The default page layout is v1.0's.
- **`--scale v1`:** v1.0's coordinate scaling (divide by the largest coordinate value) instead of the range scaling described above.
- **GMT gene sets:** `stat` reads `.gmt` files (MSigDB, Enrichr).
- **Compressed inputs:** any input may be gzip-compressed.
- **Ensembl IDs** are matched without their version suffix (`--keep-versions` matches them as written).
- **Bundled data** is v1.0's, unchanged, and documented as a 2009 snapshot (UniGene was retired in 2019).

**Everywhere:**
- **No silent overwrites:** an output may not overwrite an input file or an `.ini` file, and an output path that is a symbolic link is refused (so a link planted in a received folder cannot redirect a write). Outputs are written atomically, so a failed run leaves earlier results intact.
- **Better input errors:** errors give the file and line number. An empty file is a clean error (v1.0 crashed).
