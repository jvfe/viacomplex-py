# Tests

```bash
uv run pytest                     # from the package root; or: python -m pytest
```

The suite is self-contained: it needs only Python, the package and the test dependencies (`pytest`,
`pypdf`; `uv sync` installs them, or `pip install pytest pypdf`). It runs from a source checkout or
an unpacked sdist. Nothing outside this folder and the package is read.

## What is checked

The tests are grouped by the v1.0 module whose behaviour they pin (`statsub/`, `landsub/`,
`landtop/`, `landdata/`, `landplot/`, `ViaComplex_cl/`; see each folder's README). Many compare
ViaComplex 2 with ViaComplex V1.0 itself, using material in `reference/`:

| `reference/` | What it is |
|---|---|
| `baseline/stat/`, `baseline/land/`, `baseline/grid/` | Outputs recorded from the instrumented v1.0 build: stat reports, land/landtop points, and the grids v1.0 drew (gzipped) |
| `v1_bundle.sha256` | SHA-256 of the 2009 bundle's data files. The package ships identical copies; `reference.shipped()` checks them against these hashes |
| `ViaComplex_cl.f90` | v1.0's command-line source, for the verbatim about/citations texts |

Each suite also has frozen v1.0 runs and synthetic cases in its own `fixtures/`. At the end of a run,
each suite prints `equivalence cases executed: N`, the number of tests that compared against v1.0.

## The live v1.0 oracle (optional)

166 tests run v1.0 itself, side by side with ViaComplex 2: the 2009 32-bit binary and an instrumented
gfortran build. Those binaries are not shipped. Point the suite at them to include these tests:

```bash
uv run pytest --oracle-dir=../../analysis/viacomplex/oracle    # or set VIACOMPLEX_ORACLE_DIR
```

The folder must hold `bin/ViaComplex_cl_linux/` and `instrumented/` (`analysis/viacomplex/oracle/` in
the modernization repository; the instrumented build is made with its `build.sh`). Without it these
tests are deselected and the run says how many. With it, a missing binary fails the test; it never
skips. The tests are marked `oracle`, so `-m oracle` runs only them and `-m "not oracle"` none.
