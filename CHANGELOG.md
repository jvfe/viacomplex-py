# Changelog

## 2.0.0 (unreleased)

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
