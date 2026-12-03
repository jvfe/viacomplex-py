# ViaComplex

ViaComplex analyses gene-expression data in the context of gene networks:

- **`stat`**: activity and diversity statistics of gene sets (GFAGs) between two conditions, with
  bootstrap p-values and false-discovery-rate control.
- **`land`**: an expression landscape: the expression of each gene mapped onto a network layout
  (the built-in 180-gene genome-maintenance network, or your own) and smoothed into a map that
  shows which regions of the network change together.
- **`landtop`**: a topological-overlap landscape that shows the tightly knit regions of a network.

![A two-sample expression landscape](https://raw.githubusercontent.com/jvfe/viacomplex-py/main/docs/images/builtin_two_sample.png)

ViaComplex 2 is a Python rewrite, by João Cavalcante, of ViaComplex V1.0 (2009, Fortran; Mauro A. A.
Castro, Jose Rybarczyk et al., UFRGS). It reads
the same input files and writes the same report layout, and fixes v1.0's known defects; see
[Differences from V1.0](https://github.com/jvfe/viacomplex-py/blob/main/docs/differences-from-v1.md).

## Install

Python 3.11 or newer. From [PyPI](https://pypi.org/project/viacomplex/):

```bash
pip install viacomplex          # or: uv pip install viacomplex
```

This installs the `viacomplex` command (NumPy, SciPy and matplotlib come with it). To install just
the command in its own environment, use `uv tool install viacomplex` or `pipx install viacomplex`.
The development version: `pip install git+https://github.com/jvfe/viacomplex-py`.

## Quick start

```bash
viacomplex stat expression_a_b.dat gfags.dat --seed 1      # gene-set statistics -> stat.csv
viacomplex land expression_a_b.dat --samp 2                # landscape of the built-in network -> plot.pdf
viacomplex stat counts.tsv gfags.dat --exp trt_1,trt_2 --ctr ctrl_1,ctrl_2  # RNA-seq matrix, replicates averaged
viacomplex land expression_a_b.dat my_network.tsv --samp 2 # ... of your own network
viacomplex landtop my_network.tsv                          # topological overlap -> plot.pdf
viacomplex land expression_a_b.dat --samp 2 --layout figure --landfile fig.svg  # publication figure
viacomplex help land                                       # options; also: about, citations, version
```

Your own network can be a plain edge table, one link per row with both genes' coordinates
(`gene_a gene_b gene_a_x gene_a_y gene_b_x gene_b_y`), or a Medusa or Pajek file; lay it out in
any tool you like. The example files ship with the package. **The [tutorial](https://github.com/jvfe/viacomplex-py/blob/main/docs/tutorial.md)
walks through a full analysis**: from an expression table and a gene-set list, to your own network,
to landscape figures, and a published example.

## Documentation

| Page | Contents |
|---|---|
| [Tutorial](https://github.com/jvfe/viacomplex-py/blob/main/docs/tutorial.md) | A full analysis, step by step, with the bundled example data |
| [File formats](https://github.com/jvfe/viacomplex-py/blob/main/docs/file-formats.md) | Expression files, gene-set lists, networks (edge tables, Medusa, Pajek), and every output |
| [Differences from V1.0](https://github.com/jvfe/viacomplex-py/blob/main/docs/differences-from-v1.md) | v1.0's `set` parameters as command options, and every intended change in results |
| [Changelog](https://github.com/jvfe/viacomplex-py/blob/main/CHANGELOG.md) | Release notes |
| [Modernization notes](https://github.com/jvfe/viacomplex-py/tree/main/docs/modernization/) | How each v1.0 module was rewritten and proven equivalent |

**Exit codes:** 0 success; 1 an input could not be read or is malformed (the message names the file
and line), or an output could not be written, and then **nothing is written**; 2 invalid command
line, including an unusable output path, checked before any work.

Prefer the installed `viacomplex` script to `python -m viacomplex`, which imports any planted module
(`numpy.py`…) from the current folder; if you must, use `python -I -m viacomplex`.

## Development

```bash
uv sync                  # creates .venv with the dev tools (pytest, pypdf)
uv run pytest            # the whole suite, from this folder
```

Without uv: `pip install . pytest pypdf && python -m pytest` from a clone of the repository. The suite is self-contained (it also
runs from an unpacked sdist) and needs nothing beyond Python; see [`tests/README.md`](https://github.com/jvfe/viacomplex-py/blob/main/tests/README.md).
Releases are published by pushing a version tag; see [`docs/releasing.md`](https://github.com/jvfe/viacomplex-py/blob/main/docs/releasing.md).

The tests are in `tests/`, one folder per v1.0 module:

| Tests | Code (`src/viacomplex/`) | Replaces (v1.0) |
|---|---|---|
| `tests/statsub/` | `io`, `stats`, `report`, `cli` (stat), `_cli` (shared CLI helpers) | statsub.f90 |
| `tests/landsub/` | `network`, `land`, `land_cli` | landsub.f90 |
| `tests/landtop/` | `topology`, `landtop_cli` | landtop.f90 |
| `tests/landdata/` | `grid` | landdata.f90 and landdata_top.f90 |
| `tests/landplot/` | `render` | landplot.f90 and dislin.f90 |
| `tests/ViaComplex_cl/` | `main` (the `viacomplex` command), `legacy_texts` | ViaComplex_cl.f90 and ViaComplexGlobals.f90; lista.f90 (`ls`) retired |

Many tests compare ViaComplex 2 with v1.0 using outputs recorded from v1.0, shipped in
`tests/reference/`. 166 more run v1.0 itself side by side; its binaries are not shipped, so those
are opt-in: `uv run pytest --oracle-dir=../../analysis/viacomplex/oracle` (or set
`VIACOMPLEX_ORACLE_DIR`). The dependency floors in `pyproject.toml` are the oldest versions the full
suite passes on; `uv.lock` pins the versions used in development.

## Licence

GNU General Public License, version 3 or (at your option) any later version
(`GPL-3.0-or-later`); see [`COPYING`](https://github.com/jvfe/viacomplex-py/blob/main/COPYING).
