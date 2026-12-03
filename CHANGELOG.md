# Changelog

## 2.1.0 (2026-12-03)

### Added
- Figure formats `.svg`, `.png`, `.tif` and `.tiff` (with `--dpi`, default 300), besides `.pdf`,
  `.eps` and `.ps`. A `.png` name used to get `.pdf` added.
- `--layout figure` for publication: the map and colour bar only, `--width` mm wide (default 89,
  one journal column), text at `--font-size` points; the caption is stored in the file's metadata.
- `--scale v1`: v1.0's coordinate scaling, so a network keeps its size relative to its layout's origin.
- GMT gene-set files (`.gmt`, MSigDB / Enrichr) for `stat`.
- Gzip-compressed inputs, recognised by content.
- Ensembl IDs are matched without their version suffix; `--keep-versions` matches them as written.

### Changed
- The tutorial and file formats document the bundled network, gene-ID table and gene sets as v1.0's
  2009 data (UniGene was retired in 2019).

## 2.0.0 (2026-12-02)

ViaComplex 2: a Python rewrite of ViaComplex V1.0 (2009, Fortran with DISLIN). It reads v1.0's input
files and writes its report layout; every intended change from v1.0 is listed in
[docs/differences-from-v1.md](docs/differences-from-v1.md).

### Added
- One `viacomplex` command with `stat`, `land`, `landtop`, `about`, `citations`, `version` and
  `help`, replacing v1.0's interactive prompt; v1.0's `set` parameters are command options.
- `stat --seed` for a reproducible bootstrap; `land`/`landtop --points` to export the landscape
  points as CSV; `land --record-log` to choose where missing nodes are listed.
- Pajek networks in `land` (v1.0's help promised them; v1.0 did not read them).
- Edge tables as networks in `land` and `landtop`: one link per row with both genes' coordinates
  (`gene_a gene_b gene_a_x gene_a_y gene_b_x gene_b_y`), header optional, extra columns ignored.
- Named expression columns for `stat` and `land`: `--exp` / `--ctr` (replicates averaged) and
  `--gene-col` read gene × samples matrices such as RNA-seq tables, including R and pandas exports.
  A v1.0-layout read of a wider table now warns that the extra columns were ignored.
- `--log2` for log2 input, with a warning when data look log-scaled; optional `--min-signal` and
  `--pseudocount` for low counts, recorded on a `Signals:` line in `stat.csv` and in the caption.
- `--palette` for `land` and `landtop`: any matplotlib colormap (e.g. `viridis`, `cividis`, `RdBu_r`);
  the default `v1` keeps v1.0's palettes.
- Documentation: a [tutorial](docs/tutorial.md) with a full analysis, [file formats](docs/file-formats.md),
  and per-module [modernization notes](docs/modernization/).

### Changed
- Figures are drawn with matplotlib. One-sample and topological-overlap maps use DISLIN's RAIN
  colour table byte for byte (it replaced matplotlib's `jet`, which ran about 0.1 hotter above 0.4),
  and flat maps reproduce DISLIN's 2x2 interpolated cells (`crvmat`), both checked against DISLIN.
- Statistics: seeded gene-level bootstrap, Benjamini–Hochberg FDR, `NA` for undefined values (see
  the differences page for each fix of v1.0's behaviour).
- Requires Python 3.11 or newer, NumPy 2.0+, SciPy 1.13+ and matplotlib 3.9+.

### Fixed
- v1.0's defects in the bootstrap, FDR, landscape grid, network reading, captions and file naming;
  each is described on the differences page.
