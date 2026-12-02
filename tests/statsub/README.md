# statsub characterization tests (ViaComplex `stat`, Phase 1)

These tests define "done" for the Python rewrite of `legacy/viacomplex/statsub.f90`
(and the `set` checks in `ViaComplex_cl.f90:105-414`). Each test names the
`RULE-NNN` id(s) it pins (`analysis/viacomplex/BUSINESS_RULES.md`) in its name.
Decided replacements (`MODERNIZATION_BRIEF.md` §7, Q2a-Q2h, Q4, Q5) are the oracle
for the default mode. The 2009 binary is the oracle for `compat_v1` mode.

## Running

```sh
cd modernized/viacomplex   # the package root
uv run pytest -q tests/statsub                 # whole suite
uv run pytest -q tests/statsub -k rule008      # every test that pins RULE-008
uv run pytest -q tests/statsub/test_oracle_live.py --oracle-dir=../../analysis/viacomplex/oracle   # live dual execution only
```

At the end the session prints `equivalence cases executed: N`. That is the
number of tests that actually compared against a legacy output (the live
oracle, the frozen oracle fixtures, or the recorded BASELINE). If equivalence
tests were selected and N is 0, the run fails.

## The oracle

`conftest.py` provides these fixtures:

- `oracle(expr, gfag=None, *, idmode="symbol", nboot=1000, fdrcut=0.05) -> str` runs
  the 2009 binary and returns `out.csv` as text (decoded as latin-1).
- `oracle_raw(...)` returns an `OracleRun(csv_text|None, console, command)` for error paths.

These tests run only when the oracle is configured (`--oracle-dir` or `VIACOMPLEX_ORACLE_DIR`, see
`tests/README.md`; `VIACOMPLEX_ORACLE_BIN` overrides the binary folder). Then a missing binary
(`bin/ViaComplex_cl_linux/viacomplex.exe`) **fails** the test; it never skips. A missing frozen fixture or baseline file fails the same way. The exact
command is in `oracle_runner.py`. Inputs are copied into a fresh temp workdir
under short names, because the legacy tokenizer ends a line at `/` (RULE-034).

## Layout

| File | What it pins |
|---|---|
| `test_io.py` | `read_expression`, `read_gfags`, `gfag_file_for`: RULE-001 (no truncation), 034/047 (Q5, `/` is ordinary), 044, 046 (Q2g), 048, 049, 050, 051, 053 |
| `test_expression_columns.py` | New in v2: `Columns` (named columns, replicate means, R/pandas exports), `log2`, `looks_log_scaled`, `adjust_signals` (`--min-signal`, `--pseudocount`). The commands are tested in `tests/ViaComplex_cl/test_expression_options.py` |
| `test_stats_observed.py` | M, m, N1/N2, H1/H2, N_alpha, H_alpha, counts, not-found, duplicates counted once, negative signals rejected: RULE-001, 002 (Q2a), 003 (Q2b), 052 (Q2h), 053, 072, 073 |
| `test_stats_bootstrap.py` | gene-level uniform seeded null, `(c+1)/(n_def+1)` for both tails, `n_def`, the `min(100, nboot)` floor: RULE-004 (Q2c), 005 (Q2d), 006 (Q2e) |
| `test_stats_ranks_fdr.py` | ORD, FDR columns, BH step-up on p (`*`) and on p_low (`#`), NA exclusion: RULE-007, 008 (Q2f), 038 |
| `test_stats_properties.py` | property checks over fixed random datasets (N in [0,1], ranks invariant to row order, BH reference, p and p_low on the `n_def` grid) |
| `test_report_csv.py` | stat.csv bytes: RULE-072, 073, 049, 067, seed line (Q2c), `NA` cells |
| `test_cli.py` | `viacomplex stat`: RULE-037, 038, 044, 046, 043 (Q5), 050, 051, 066, 067, 034, Q4 flag |
| `test_compat_baseline.py` | compat_v1 against the recorded BASELINE for all 7 idmodes, and default mode against BASELINE deterministic columns |
| `test_compat_synthetic.py` | compat_v1 against the frozen oracle outputs of the synthetic fixtures |
| `test_oracle_live.py` | live dual execution: frozen fixtures still match the binary, compat matches fresh runs (fixtures and random inputs), and legacy facts the default tests rely on |

Helpers: `helpers.py` (stat.csv parser, column masks, exact null enumeration,
binomial tolerance) and `oracle_runner.py`.

## How things are compared

- **Deterministic cells** are compared byte for byte after splitting the line
  on `;`. These are GFAG, GENES, M_Alpha, N_Alpha1/2, H_Alpha1/2, N_Alpha and
  H_Alpha. So are every non-row line (title, labels, headers, footer counts,
  glossary, not-found block) and the trailing spaces of the fixed-width
  Fortran formats. The extra `Bootstrap seed:;<seed>` line is dropped before
  comparing with legacy output.
- **p-values** must fall within 4 binomial standard errors
  (`helpers.assert_p_close`). The expected value is either the mean of several
  oracle runs (its variance is added) or the exact null probability.
  `helpers.exact_exceed_prob` gets that probability by enumerating every
  m-tuple: uniform over genes for the default mode, or legacy `nint` row
  weights for compat (`nint_row_weights`). Near-ties whose float outcome
  depends on summation order are bracketed by a `(strict, loose)` interval.
- **Default-mode p-values are conditioned on defined draws** (decision of
  2026-11-28, amending Q2e/Q2f). A draw whose statistic is undefined (a zero
  total, or H1 + H2 = 0) is dropped: `p_n`/`p_h` = (above + 1)/(n_def + 1) and
  `p_n_low`/`p_h_low` = (below + 1)/(n_def + 1), with strict counts, and
  `n_def_n`/`n_def_h` hold n_def. p is NA when the observation is undefined or
  n_def < min(100, nboot). `*` is BH on p, `#` is BH on p_low, and `*` wins if
  both apply. Default-mode expectations use
  `exact_exceed_prob(..., conditional=True)` (and `tail="lower"` for p_low), and
  pass the row's `n_def_*` to `assert_p_close`. Compat expectations keep the
  unconditioned defaults (count/nboot).
- **Structural p-values** are compared exactly. In default mode, a group
  holding the maximum ratio has p = 1/(n_def+1) exactly, and a group holding
  the minimum ratio has p_low = 1/(n_def+1), so it is flagged `#`. When the pool
  has no zero-total gene, n_def = nboot. `conftest.ranks_without_zero_gene()`
  builds such a pool from `ranks`, and the tests of exact ties (RULE-007) use it.
  In compat mode, a NaN observation gives p = 0. Their ORD/FDR/SIG cells are
  therefore exact.
- **Duplicates and negative signals** (2026-11-28, default mode only): a
  repeated (group, gene) row is ignored and listed in `StatResult.duplicates`.
  The group key is case-insensitive and the gene is matched exactly. A
  negative signal is an error: `analyze` raises `ValueError`, and
  `read_expression(nonnegative=True)` raises `InputFormatError` with the line
  number. compat_v1 keeps v1.0's behaviour for both.

## Fixtures

`fixtures/synthetic/<name>/{expr.dat,gfags.dat}` are small hand-designed inputs:

| name | exercises |
|---|---|
| basic | RULE-001/002/003 spec examples, a 2-probe gene, an unmatched gene, a zero-total group, a single-gene group, a gene in two groups |
| groups | case-variant group names, a duplicate row, IDs and group names over 40 characters, tab, comma and extra-field input |
| zero_totals | one array summing to 0, H1+H2 = 0, a regular group (all genes matched) |
| negative | negative signal (legacy H_alpha = -21.4786), CRLF input |
| ranks | max-ratio ties, NA groups (zero-total gene, no matched gene): structural ORD/FDR/SIG |

`fixtures/oracle/<name>/run{1..5}.csv` are byte-exact legacy outputs (5 runs,
nboot 5000, fdrcut 0.05, idmode symbol). `COMMAND.txt` holds the exact stdin.
To re-freeze them:

```sh
uv run python tests/statsub/fixtures/freeze_oracle.py
```

## Adding a case

1. Create `fixtures/synthetic/<new>/expr.dat` and `gfags.dat` (header line first; no `/` in
   the inputs if you want the legacy binary to read them).
2. Run `freeze_oracle.py` to record `fixtures/oracle/<new>/`.
3. Add `<new>` to `CASES` in `test_compat_synthetic.py` and `test_oracle_live.py`. That gives
   compat byte-exact plus statistical checks automatically.
4. For the default mode, add a test whose expected literals are derived from the legacy formula,
   changed only where a §7 decision says so. Name the rule (`test_rule0NN_...`).
5. Do not delete a test for unimplemented behaviour. Mark it
   `@pytest.mark.skip(reason="pending RULE-NNN")` and remove the mark when it lands. Never
   skip a comparison because the oracle or a fixture is missing.
