# Transformation notes: ViaComplex_cl (+ ViaComplexGlobals, lista) → the `viacomplex` command (Phase 4)

- **Date:** 2026-11-28
- **Legacy:**
  - `legacy/viacomplex/ViaComplex_cl.f90` (964 lines): the interactive prompt, the `set` parser and validation, help, about, citations, licence, the startup sequence and the reference-file check.
  - `ViaComplexGlobals.f90` (35 lines): the session state.
  - `lista.f90` (52 lines): `ls`.
- **Target:** `../src/viacomplex/main.py`, `__main__.py` and `legacy_texts.py`, 77 lines. Each command module also exposes `add_*_command`:
  - `statsub/…/cli.py`;
  - `landsub/…/land_cli.py`;
  - `landtop/…/landtop_cli.py`;
  - shared helpers in `statsub/…/_cli.py`;
  - figure options in `landplot/…/render.py`.
- **Packaging:** the umbrella distribution `viacomplex-cli` installs every part and owns the `viacomplex` script and `python -m viacomplex` (D-46).
- **No approval gates** (Joao, 2026-11-27). Decisions are D-41 to D-46 in `analysis/viacomplex/DECISIONS.md`.

> **Layout note (2026-11-28):** the six distributions were merged into one package, `viacomplex` (DECISIONS.md D-55). Source paths below point to `modernized/viacomplex/src/viacomplex/`; line numbers are from before later edits and are approximate.

## How equivalence was judged

- **No new computation:** Phase 4 replaces only the prompt; `stat`, `land` and `landtop` are the already-proven modules. The proof is therefore that each v1.0 setting reaches its command with v1.0's name, default and range, and that the commands run end to end through the unified entry point.

| Evidence | Result |
|---|---|
| pytest (`uv run pytest` in `ViaComplex_cl/`) | **75 passed** |
| Settings | Every `set` parameter (RULE-036 to RULE-045) checked as an option with v1.0's default (RULE-062) and allowed values. 17 invalid values exit 2 and write nothing. Range bounds are inclusive. |
| End to end | `viacomplex stat`, `land --samp 2` and `landtop gmmodel --type3d 3d_surface` write `stat.csv`, PDF and EPS on the shipped data. `python -m viacomplex` and the installed script both work. Exactly one distribution declares the `viacomplex` script. |
| about/citations | v1.0's text verbatim. This is checked line by line against `ViaComplex_cl.f90`, the only test that reads the legacy tree. |
| All suites | **1,666 tests green**: statsub 333, landsub 529, landtop 295, landdata 221, landplot 213, ViaComplex_cl 75. `compare.py`: 80/80 cases same. |
| Canary | v1.0's `nboot` default 5000 → 4999: 1 test failed |

## Mapping

| v1.0 | Lines | v2 |
|---|---|---|
| Prompt loop and dispatch (RULE-033) | `ViaComplex_cl.f90:36-103` | `main.py` (`build_parser`, subcommands) |
| `set` parser and validation (RULE-036 to RULE-045) | 105–381 | options on `stat` (`cli.py`), `land` (`land_cli.py`), `landtop` (`landtop_cli.py`) and figure options (`render.add_figure_options`) |
| Default settings (RULE-062) | 384–407 | option defaults |
| about, citations | 416–503 | `legacy_texts.py` (verbatim) and `main.py` |
| help | 505–915 | argparse `--help` on each command, plus `README.md` |
| Reference-file check (RULE-035) | 918–964 | dropped: the data ships in the package (D-44) |
| Session state | `ViaComplexGlobals.f90` | none: per-run options |
| `ls` (RULE-069) | `lista.f90` | dropped (Q8, D-43) |

## Deliberate deviations

- **No REPL (Q7, D-42):** there is no `set default` and no `exit`. Options replace session state, so a run is reproducible from its command line.
- **Aliases:** `--samp` and `--type3d` are the v1.0 names; `--samples` and `--plot-type` are the clearer ones.
- **`license` is not offered** until brief Q11 settles the licence (D-45). The v1.0 sources disagree: the headers say GPLv2 or later, the `license` command GPLv3.
- **Usage errors exit 2 without writing anything,** where v1.0 printed "Ambiguous parameter" and kept the old value.

**Not migrated:**
- the Windows handles in `ViaComplexGlobals` (`ghInstance`, `ghModule`, `ghwndMain`, `SIZEOFAPPNAME`), which are unused;
- v1.0's help text pages, which argparse help and the README replace (checked against BUSINESS_RULES.md).

## Follow-ups

- **Brief Q9 to Q11:** unreviewed medium rules, scope, licence.
- **Phase 3 UAT sign-off.**
- **Optional:** merge the six distributions into one once the layout no longer needs to mirror the legacy modules (D-02).

## Architecture review

The architecture-critic agent built all six wheels, installed them non-editable into a fresh environment and ran the commands. It found **1 HIGH** defect, which is fixed (D-49):

| # | Severity | Finding | Fix |
|---|---|---|---|
| H1 | HIGH | A clean `land` run silently deleted whatever file was at `--record-log` (e.g. `--record-log notes.txt`) | Only a file that starts like a ViaComplex record log is removed, with a note; others are left alone (D-15). Tests cover a foreign file, our own log and a v1.0 log |
| M1 | MEDIUM | A bad `--record-log` failed after the figure was written, with exit 1 | A directory or missing parent is rejected before work (exit 2); a failed stale-log removal is only a warning |
| M2 | MEDIUM | The README quick start and the Phase 4 tests used sample files from the 2009 oracle folder | `modernized/viacomplex/examples/` (v1.0's samples, unchanged) |
| M3 | MEDIUM | `stat.csv` called itself V.1.0; the version was hard-coded | v2 title in default mode (D-48); version from the package metadata |
| M5 | MEDIUM | Errors didn't name the subcommand; no `help` | `viacomplex stat: error: …`, a `--help` pointer, `viacomplex help [command]` |
| L1–L6 | LOW | prog names, stale help text, README inaccuracies, a PS warning, Ctrl-C and broken pipe, test gaps | all fixed; the about/citations check now compares the full line sequence |

**Not applied: left for the approver.**
- **M4, six distributions where one would do.** The reviewer recommends a uv workspace now, or merging into one `viacomplex` distribution. Unversioned installs by non-uv tools could resolve the in-house names from PyPI. Merging restructures every project, so it is listed as an open decision at the end of the run rather than done unasked. The two shortcut scripts stay (D-46).
- **M6, release gates.** Phase 3's UAT sign-off, brief Q10 (does anything script v1.0's prompt through stdin?), Q11 (licence: every pyproject says TBD) and a person's confirmation of Q7/Q8, which Claude decided under delegation.
- **L7 (nits).** The obscure lambda was replaced by a named function. `--samp 02` is accepted, which is harmless.
