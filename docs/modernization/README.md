# Modernization notes

ViaComplex 2 was rewritten module by module from the v1.0 Fortran sources. Each note records how one
v1.0 module was transformed, which business rules it implements (with v1.0 file:line citations),
how it was proven equivalent to v1.0 (and where it intentionally differs), and what reviewers found.

| Note | v1.0 module | Code (`src/viacomplex/`) | Tests |
|---|---|---|---|
| [statsub.md](statsub.md) | statsub.f90 | `io`, `stats`, `report`, `cli`, `_cli` | `tests/statsub/` |
| [landsub.md](landsub.md) | landsub.f90 | `network`, `land`, `land_cli` | `tests/landsub/` |
| [landtop.md](landtop.md) | landtop.f90 | `topology`, `landtop_cli` | `tests/landtop/` |
| [landdata.md](landdata.md) | landdata.f90, landdata_top.f90 | `grid` | `tests/landdata/` |
| [landplot.md](landplot.md) | landplot.f90, dislin.f90 | `render` | `tests/landplot/` |
| [ViaComplex_cl.md](ViaComplex_cl.md) | ViaComplex_cl.f90, ViaComplexGlobals.f90 | `main`, `legacy_texts` | `tests/ViaComplex_cl/` |

Notes for the modules that were merged or retired (landdata_top, DISLIN, ViaComplexGlobals, lista)
are in `analysis/viacomplex/notes/` of the modernization repository, with the brief, decisions and
verification records.
