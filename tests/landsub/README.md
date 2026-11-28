# landsub characterization tests (ViaComplex `land`, Phase 2)

These tests define "done" for the Python rewrite of `legacy/viacomplex/landsub.f90` up to the
call to `landdata` (gridding and plotting are Phase 3). They also cover the network parsing it
shares with `landtop.f90:61-265`. Each test names the `RULE-NNN` id(s) it pins
(`analysis/viacomplex/BUSINESS_RULES.md`), or the decision it pins (`q2i`, `q2j`, `q4`), in its
name or in a one-line comment.

- **Default mode:** the oracle is the decided replacements in `MODERNIZATION_BRIEF.md` §7:
  - Q2i: unmatched nodes and their links are excluded.
  - Q2j: the built-in model is joined by ORD_NETWORK, with validation.
  - Q5: Pajek is read by `land`, there is no 40/20-character truncation, and tags are
    case-insensitive.
- **`compat_v1=True` mode:** the oracle is the instrumented v1.0 build.

## Running

```sh
cd modernized/viacomplex   # the package root
uv run pytest -q tests/landsub                       # whole suite
uv run pytest -q tests/landsub -k rule010            # every test that pins RULE-010
uv run pytest -q tests/landsub/test_oracle_live.py --oracle-dir=../../analysis/viacomplex/oracle   # live dual execution and legacy facts only
```

At the end the session prints `equivalence cases executed: N`. That is the number of tests that
actually compared against a legacy output (the live instrumented oracle, a frozen oracle fixture,
or the recorded baseline). If equivalence tests were selected and N is 0, the run fails.

## The oracle

The live oracle is `instrumented/` in the oracle folder (`analysis/viacomplex/oracle/` in the modernization repository): v1.0 built with gfortran, with
`landdata` replaced by a stub that dumps the points it receives to `points.dat`. To build it, run
`build.sh` there.

- `conftest.py` puts that directory on `sys.path` (on first use) and provides the fixture
  `instr(expr, network=None, *, samp=2, build="edgenode", idmode="symbol", landfile="plot.pdf")`,
  which returns `instr_runner.InstrRun`.
- These tests run only when the oracle is configured (`--oracle-dir`, see `tests/README.md`); without it they are deselected and the run says how many. When it is configured, a missing binary **fails** the test; it never skips. Point
  `VIACOMPLEX_INSTR_BIN` at another build to override the path.
- A missing baseline, frozen fixture or shipped data file also fails the test.

Comparisons are made within `rel=1e-6`, with the same count and the same order. v1.0 computes in
32-bit REAL and writes `ES16.8E2`.

## Layout

| File | What it pins |
|---|---|
| `test_network_medusa.py` | Medusa reader: RULE-057 (case-insensitive tags), 059 (structure, errors with file line), 010 (de-dup: last occurrence, self-loops), 061 (file line of the bad edge), names untruncated, case-sensitive, duplicates rejected |
| `test_network_pajek.py` | Pajek reader: RULE-057/058 (accepted by land), 060 (declared idx 1..N, N checked, `*Edges`/`*Arcs`, weights ignored, quoted names), 061, shipped `stab_network.net` equals `stab_network.dat` |
| `test_land_model.py` | `load_builtin_model`/`load_model`: RULE-055, 056/Q2j (ID join equals the positional join on the shipped files; missing/extra/duplicate ORD is a `ModelError`; no hard-coded 180), RULE-044 idmodes |
| `test_land_points.py` | `landscape_points`: RULE-009 (exact, case-sensitive, full-length mean), 011 (midpoint/means), 012 (build), 054 (one-sample), Q2i exclusion, compat_v1 |
| `test_land_properties.py` | seeded random networks: midpoint/mean invariants, node order, edgenode = node + edge, default = compat minus unmatched nodes and their links |
| `test_record_log.py` | `write_record_log`: RULE-068 headings, full IDs, order, overwrite, landfile |
| `test_cli.py` | `viacomplex-land land`: defaults (RULE-041 samples 1, RULE-045 edgenode), points CSV, record log, exit 1 with nothing written, exit 2 usage errors, RULE-043 `--points` guard, hidden `--compat-v1` |
| `test_figure_cli.py` | Phase 3 figure wiring: `--landfile` naming (RULE-065), settings reach grid and caption (RULE-039, 070), `--clockw`/`--plot-type` reach draw (RULE-040, 042), out-of-range = exit 2 and input/D-34 errors = exit 1 with nothing written and an existing figure kept (RULE-066) |
| `test_compat_baseline.py` | compat (and default where every node matches) against the 7 recorded `baseline/land/` cases; Pajek baseline (RULE-057) |
| `test_compat_synthetic.py` | compat and default against the frozen oracle outputs of `fixtures/synthetic/*` |
| `test_oracle_live.py` | live: frozen fixtures still equal fresh runs; compat equals fresh runs on the shipped data and seeded random inputs; legacy facts (Pajek rejected, `*Nodes`/missing `*nodes`/too small = format error, node-edge message gives the de-duplicated position, 40-character truncation, A20 log cut, log wording) |

The helpers are in `helpers.py`. It holds the points.dat and record-log parsers, the
`rel=1e-6` point comparison, and small literal reference readers (`ref_medusa`, `ref_dedup`,
`ref_codes_column`). Those readers are used only to derive expectations, never as the code under
test.

## Adding a case

1. **A synthetic equivalence case.**
   - Create `fixtures/synthetic/<name>/` with `expr.dat` and, optionally, `net.dat` (Medusa; omit
     it to use the built-in model).
   - Add `case.json`:
     `{"samp": 2, "build": "edgenode", "idmode": "symbol", "rules": ["RULE-0NN"], "note": "...", "network": true}`.
   - Keep IDs at 40 characters or fewer, because v1.0 truncates beyond that. Keep IDs that may
     go unmatched at 20 characters or fewer, because v1.0's log cuts them.
   - Run `uv run python tests/landsub/fixtures/freeze_oracle.py` to record
     `fixtures/oracle/<name>/`.
   - The case is then picked up by `test_compat_synthetic.py` and `test_oracle_live.py`
     automatically.
2. **A legacy fact.** Add a test to `test_oracle_live.py` that uses `instr`, asserts what v1.0
   prints or dumps, and calls `equivalence.record()`. If the new behaviour differs on purpose,
   assert it in the same test and name the rule.
3. **A contract test.** Put it in the matching `test_*.py`, with literal inputs and outputs, and
   name the rule in the test name.

There are no credentials in this code or its fixtures.
