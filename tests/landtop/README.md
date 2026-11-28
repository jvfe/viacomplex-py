# landtop characterization tests (ViaComplex `landtop`, Phase 2)

These tests define "done" for the Python rewrite of `legacy/viacomplex/landtop.f90` up to the
call to `landdata_top` (gridding and plotting are Phase 3): `viacomplex.topology` (degree,
topological overlap, TO landscape points) and the `viacomplex-landtop` command
(`viacomplex.landtop_cli`). Network parsing is the shared reader from landsub
(`viacomplex.network`); it is tested in depth there and only checked for landtop here. Each test
names the `RULE-NNN` id(s) it pins (`analysis/viacomplex/BUSINESS_RULES.md`) in its name or in a
one-line comment.

- **The oracle** is the instrumented v1.0 build. overlap_points must equal it within `rel=1e-6`,
  with the same count and the same order. That includes both copies of every unordered pair: v1.0
  loops over ordered pairs (RULE-029), and the rewrite keeps that.
- **Intended differences:**
  - The new reader accepts every tag capitalisation (D-05; v1.0 landtop rejects `*EDGES` and
    `*VERTICES`, RULE-058).
  - Errors give the real file line.
  - An omitted network selects the built-in model. v1.0 printed "Expecting parameter".
  Each of these is pinned live next to the new behaviour.
- **Not migrated:** RULE-026 (kviz, with its uninitialised `conta`) and RULE-027 (clustering,
  `ligmat`). v1.0 computed them and never used them. The tests only document that they are not in
  the output.

## Running

```sh
cd modernized/viacomplex   # the package root
uv run pytest -q tests/landtop                                  # whole suite
uv run pytest -q tests/landtop -k rule028                       # every test that pins RULE-028
uv run pytest -q tests/landtop/test_oracle_live.py --oracle-dir=../../analysis/viacomplex/oracle     # live dual execution and legacy facts only
```

At the end the session prints `equivalence cases executed: N`. That is the number of tests that
actually compared against a legacy output (the live instrumented oracle, a frozen oracle fixture,
or a recorded baseline). If equivalence tests were selected and N is 0, the run fails.

## The oracle

The live oracle is `instrumented/` in the oracle folder (`analysis/viacomplex/oracle/` in the modernization repository): v1.0 built with gfortran, with
`landdata_top` replaced by a stub that writes `points.dat`. That file holds the header
`# landdata_top n=<N>`, then x, y and TO in ES16.8E2. To build it, run `build.sh` there.

- `conftest.py` puts that directory on `sys.path` (on first use) and provides two fixtures:
  - `instr_top(network=None)`, which runs `landtop gmmodel` when network is None;
  - `instr_raw(stdin, files)`, for command lines such as a bare `landtop`.
- These tests run only when the oracle is configured (`--oracle-dir`, see `tests/README.md`); without it they are deselected and the run says how many. When it is configured, a missing binary **fails** the test; it never skips. Point
  `VIACOMPLEX_INSTR_BIN` at another build to override the path.
- A missing baseline, frozen fixture or shipped data file also fails the test.
- v1.0's Medusa reader without a `*nodes` separator, or with `*Nodes`, reads uninitialised
  variables (SEC-004). Its message changes from run to run, so that test only pins "an error, no
  points".

## Layout

| File | What it pins |
|---|---|
| `test_topology_degree.py` | `adjacency`/`degrees`: RULE-025 (node order, isolated = 0, int64), RULE-010 (duplicates, reversed edges and self-loops count once or never), csr_array, symmetric 0/1 |
| `test_topology_overlap.py` | `overlap_pairs`: RULE-028 rule-card examples (1.0, 1/3), hand-computed graphs, diagonal never emitted, TO = 0 left out, row-major order, dtypes, empty shapes, symmetry / (0, 1] / even count |
| `test_topology_points.py` | `overlap_points`/`OverlapPoints`: RULE-029 midpoints, both copies of each pair, empty (0, 2), frozen dataclass, only coords/value/pairs (RULE-026/027 not output) |
| `test_topology_properties.py` | 12 seeded random graphs (2-70 nodes) against the literal O(n^2) transcription `helpers.ref_overlap`; pairs = node pairs within distance 2; link order/orientation invariance |
| `test_network_shared.py` | landtop through the shared reader: RULE-058 any tag case, RULE-060 Pajek (`*Arcs`, weights), RULE-059/061 errors with file line; the 3 shipped networks are one graph by symbol |
| `test_cli.py` | `viacomplex-landtop`: CSV `x,y,to,i,j` equal to overlap_points exactly, `gmmodel`/omitted = built-in, exit 1 with nothing written (RULE-066), exit 2 usage errors (RULE-043 guard) |
| `test_figure_cli.py` | Phase 3 figure wiring: `--landfile` naming (RULE-065), model-1 TO caption with the settings (RULE-070), D-36 k halved by default and kept with `--compat-v1`, RULE-063 (a land figure after a landtop figure in one process has no TO caption), D-34 no-pair network = exit 1 with nothing written |
| `test_compat_baseline.py` | the 3 recorded `baseline/land/landtop_*` cases (9150 points each) |
| `test_compat_synthetic.py` | the frozen oracle outputs of `fixtures/synthetic/*`, plus literal spot checks |
| `test_oracle_live.py` | live: frozen = fresh; the shipped networks; 10 seeded random networks (Medusa/Pajek, with duplicates, self-loops, isolated nodes); legacy facts (RULE-058 tags, landtop's wording "Error in network format", node/edge message positions, bare `landtop`, self-loops only = 0 points) |
| `test_packaging.py` | the installed namespace package and the `viacomplex-landtop` script outside pytest |

`helpers.py` holds the points.dat parser, the `rel=1e-6` point comparison and the literal
reference transcriptions (`ref_dedup`, `ref_degrees`, `ref_overlap`). These are used only to
derive expectations, never as the code under test.

## Adding a case

1. **A synthetic equivalence case.**
   - Create `fixtures/synthetic/<name>/` with `net.dat` (Medusa) or `net.net` (Pajek).
   - Add `case.json`:
     `{"file": "net.dat", "format": "medusa", "rules": ["RULE-0NN"], "note": "..."}`.
   - Keep node names at 40 characters or fewer, because v1.0 truncates beyond that.
   - In Pajek files, keep the vertex indices sequential: v1.0 ignores them, the new reader uses
     them.
   - Use the tags v1.0 landtop accepts (`*edges`/`*Edges`, `*vertices`/`*Vertices`).
   - Run `uv run python tests/landtop/fixtures/freeze_oracle.py` to record `fixtures/oracle/<name>/`.
     The case is then picked up by `test_compat_synthetic.py` and `test_oracle_live.py`
     automatically.
2. **A legacy fact.**
   - Add a test to `test_oracle_live.py` that uses `instr_top` or `instr_raw`, asserts what v1.0
     prints or dumps, and calls `equivalence.record()`.
   - If the new behaviour differs on purpose, assert it in the same test and name the rule.
   - Run it a few times. Paths through uninitialised variables are not deterministic.
3. **A contract test.** Put it in the matching `test_*.py`, with literal inputs and outputs, and
   name the rule in the test name.

There are no credentials in this code or its fixtures.
