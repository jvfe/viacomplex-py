# Transformation notes: statsub → `viacomplex stat` (Phase 1 pilot)

- **Date:** 2026-11-26
- **Legacy:** `legacy/viacomplex/statsub.f90` (594 lines, Fortran 90, Intel dialect). `legacy/viacomplex` is a symlink to `../ViaComplex_cl_source_01_2009_linux`.
- **Target:** Python 3.15 package `viacomplex` (`../src/viacomplex/`, 756 lines). The CLI is `viacomplex stat <expression> [gfagfile] [--nboot N] [--fdrcut F] [--idmode MODE] [--statfile PATH] [--seed N]`.
- **Brief:** Phase 1 of `analysis/viacomplex/MODERNIZATION_BRIEF.md`, approved by Joao on 2026-11-26. The behaviour decisions are its §7 Q2a–Q2h, Q4 and Q5.

> **Layout note (2026-11-28):** the six distributions were merged into one package, `viacomplex` (DECISIONS.md D-55). Source paths below point to `modernized/viacomplex/src/viacomplex/`; line numbers are from before later edits and are approximate.

## How equivalence was proven

The 2009 binary runs on this machine, so equivalence rests on **dual execution**, not on recorded traces alone.

| Evidence | Result |
|---|---|
| pytest suite (`uv run pytest`) | **329 passed**, `equivalence cases executed: 44`. The original 320 were run 9 times, all green; 9 tests were added after the architecture review. |
| `compare.py` on the 2009 binary vs `--compat-v1`, same inputs (`analysis/viacomplex/equivalence/cases.json`) | **15/15 same**: the 7 idmodes on the 54,613-probe sample, 5 synthetic fixtures, and 3 fdrcut values. The self-check passed. |
| Default mode vs BASELINE | Every difference is attributed to a decided rule in `analysis/viacomplex/phase1-diff.md`. |

**How the cases are compared:**
- Four cases (the zero-match idmodes) are compared byte for byte with no mask.
- The other 11 mask only the p-value-derived cells (P-Value, both FDR thresholds, ORD, SIG), by fixed column position. v1.0 draws those from an unseeded generator, so they differ between its own runs.
- A scratch check confirmed the masks' scope: changing a deterministic cell (`H_Alpha`) is reported as a difference, while changing a masked p cell is not.
- The masked cells are checked statistically by the pytest suite instead: within 4 binomial standard errors of the oracle's mean over 3–5 runs, and against exact enumeration of v1.0's probe-row null.

**Canary breaks.** Each was applied to `stats.py`, the suite was run, and the code was restored:

| Change | Result |
|---|---|
| Bootstrap count `>` → `>=` (ties counted) | 42 tests failed |
| BH threshold `k·α/G` → `(k−1)·α/G` | 6 tests failed |
| v1 `nint` rounding `+0.5` → `+0.0` (compat draw) | 12 tests failed |
| ORD ties take the smallest rank instead of the largest | 17 tests failed |

`Canary: bootstrap strict > flipped to >= → 42 tests failed`

## Mapping

| Behaviour | Legacy (`statsub.f90`) | Target |
|---|---|---|
| GFAG list chosen by idmode (RULE-044/046) | 60–83 | `io.py:21-30`, `io.py:124-130`; compat fallback in `cli.py:114-120` |
| Pre-count lines, `/` check, line errors (RULE-047/048/050) | 96–176 | `io.py:57-104` |
| GFAG list read (RULE-051/053) | 178–199 | `io.py:107-121` |
| Groups in first-appearance order (RULE-052) | 201–215 | `stats.py:151-166` |
| Gene match and probe mean (RULE-001) | 217–238, 260–271 | `stats.py:139-148`, `stats.py:151-166` |
| Duplicate-row warning (RULE-053) | 240–258 | not migrated as a warning (see below) |
| N_alpha, H_alpha (RULE-002/003) | 274–326 | `stats.py:170-212` |
| Bootstrap null and p-values (RULE-004/005/006) | 328–409 | `stats.py:215-268` |
| ORD ranks and FDR thresholds (RULE-007/008) | 411–515 | `stats.py:272-293` |
| SIG flags (RULE-008) | 517–539 | `stats.py:296-321` (BH and v1) |
| stat.csv layout, counts, glossary, not-found block (RULE-072/073) | 541–591 | `report.py:45-134` |
| `set nboot/fdrcut/idmode/statfile` validation (RULE-037/038/043/044) | `ViaComplex_cl.f90` | `cli.py:38-111` |

**Structure.** This is not a translation of the Fortran:
- `io` parses the files.
- `stats` is a pure function from `(Expression, rows)` to `StatResult`, made of frozen dataclasses.
- `report` renders the result.
- `cli` validates the arguments and maps errors to exit codes.

`compat_v1` is a single flag, and its branches are marked `v1:` in the code.

### Representative behaviour side by side: observed N_alpha and H_alpha

`diff -y --width=160 <(sed -n '296,326p' legacy/viacomplex/statsub.f90) <(sed -n '179,212p' ../src/viacomplex/stats.py)`

```
                                                    >  def _plnp_sum(values: Sequence[float], total: float) -> float:
                                                    >      """Σ p·ln p over the shares p = v/total that are > 0 (RULE-003)."""
                                                    >      s = 0.0
                                                    >      for v in values:
                                                    >          p = _ieee_div(v, total)
                                                    >          if p > 0:
                                                    >              s += p * math.log(p)
                                                    >      return s
    s1=0                                            |
    s2=0                                            |  def _observed(g: _Group, compat_v1: bool) -> tuple[...]:
    do j=1, nprobegfag                              |      """(N1, N2, H1, H2, N_alpha, H_alpha) of one group."""
        if(probegfag(j,1).eq.grupo(i))then          |      n1 = n2 = 0.0
            if((genesig(j,1)/n1).gt.0)then          |      for a, b in g.values:
                plnp(j,1)=(genesig(j,1)/n1)*log(... |          n1 += a
                else                                |          n2 += b
                plnp(j,1)=0                         |      s1 = _plnp_sum([a for a, _ in g.values], n1)
            endif                                   |      s2 = _plnp_sum([b for _, b in g.values], n2)
        if((genesig(j,2)/n2).gt.0)then              |      if compat_v1:
            plnp(j,2)=(genesig(j,2)/n2)*log(...     |          # v1: m = 0 gives H = 0; m = 1 gives -0/ln 1 = NaN; ...
            else                                    |          h1, h2 = (_ieee_div(-s1, math.log(g.m)), ...) if g.m > 0 else (0.0, 0.0)
            plnp(j,2)=0                             |          return n1, n2, h1, h2, _ieee_div(n1, n1 + n2), _ieee_div(h1, h1 + h2)
        endif                                       |      # Q2a: N undefined when N1 + N2 = 0. Q2b: H undefined when m <= 1 or a total is 0.
        s1=s1+plnp(j,1)                             |      n_alpha = NAN if n1 + n2 == 0 else n1 / (n1 + n2)
        s2=s2+plnp(j,2)                             |      if g.m <= 1:
        endif                                       |          h1 = h2 = NAN
    enddo                                           |      else:
    splnp(i,1)=s1                                   |          h1 = NAN if n1 == 0 else -s1 / math.log(g.m)
    splnp(i,2)=s2                                   |          h2 = NAN if n2 == 0 else -s2 / math.log(g.m)
    if(m.gt.0)then                                  |      h_alpha = NAN if math.isnan(h1 + h2) or h1 + h2 == 0 else h1 / (h1 + h2)
        div(i,1)=-s1/log(m)                         |      return n1, n2, h1, h2, n_alpha, h_alpha
        div(i,2)=-s2/log(m)                         |
        else                                        |
        div(i,1)=0                                  |
        div(i,2)=0                                  <
    endif                                           <
    halpha(i)=div(i,1)/(div(i,1)+div(i,2))          <
    nalpha(i)=mnn(i,2)/(mnn(i,2)+mnn(i,3))          <
```

The formula is unchanged. Sums still run in file order, so the 4-decimal output agrees to the last digit. Only the undefined cases change in default mode.

## Deliberate deviations (default mode)

Each was decided in brief §7. `--compat-v1` restores v1.0 behaviour for all of them except the input-reading fixes in Q5.

| Rule | v1.0 | v2 default | Decision |
|---|---|---|---|
| RULE-002 | N_Alpha = 0/0 prints `NaN`, then p = 0 and `*` (false positive) | N_Alpha `NA`, p `NA`, SIG `NA`; the row is left out of the FDR count G | Q2a |
| RULE-003 | m = 1 prints `NaN` and gets flagged `*`; a zero total prints a plausible 0.0000 | H `NA` when m ≤ 1, when a total is 0, or when H1+H2 = 0 | Q2b |
| RULE-004 | `random_seed()` is unseeded, so runs can't be reproduced; `nint` gives the first and last rows half weight | `numpy.random.default_rng(seed)`, uniform; the seed is written to the report and `--seed` reproduces the run byte for byte | Q2c |
| RULE-005 | The null draws *probe rows*, so genes with many probes are over-weighted | The null draws *genes* (per-gene probe means) from every distinct gene in the array | Q2d |
| RULE-006 | p = count/nboot, which can be 0 | p = (count+1)/(nboot+1); undefined observed value → `NA` | Q2e |
| RULE-008 | Each row is compared with its own rank's threshold; not monotone in p | Benjamini–Hochberg step-up over the G defined rows: `*` on p, `#` on 1−p. The FDR columns keep their v1.0 definitions | Q2f |
| RULE-046 | `emblpeptide`/`emblgene` silently use the symbol list; any unknown idmode → symbol | Each mode has its own list; an unknown mode is a usage error (exit 2) | Q2g |
| RULE-052 | Group names are case-sensitive and cut to 40 characters (two long names merge) | Case-insensitive and trimmed, shown under the first spelling, never cut | Q2h |
| RULE-001 | IDs cut to 40 characters, so distinct IDs can collide | Exact, full-length match | Q5 |
| RULE-034/047 | `/` in data ends the record, warns, prompts "Abort (y/n)?" and fails | `/` is an ordinary character; paths with `/` work | Q5 |
| RULE-043 | `statfile` can overwrite inputs and the program's own `.ini` data | Refused, exit 2: the target resolves to an input file (symlinks included) or ends in `.ini` | Q5 |
| RULE-048 | An empty file crashes the session (SEC-014) | Clean error, exit 1, nothing written | Q5 |

**Choices made where the tests left a gap.** I proposed these at the test gate and nobody objected:
- The H1/H2 cells of an NA row print `NA` whenever they're undefined. Before the gate I'd described this as "the computed value"; under Q2b the computed value is undefined when m ≤ 1, and printing `NaN` would contradict the `NA` convention.
- When a row qualifies for both `*` and `#` (only possible with fdrcut ≥ 0.5), `*` wins.
- With fdrcut = 0 nothing is flagged, including p = 1.
- Names and labels longer than 40 characters print in full, so the column is wider on those lines only.
- A not-found entry shows the group's display name (its first spelling).

**Other small fixes** (Q5, "fix all clear bugs"):
- An exact signal of −1e9 is accepted; v1.0 rejected it as its "unread" sentinel.
- Trailing blank lines at the end of a file are ignored; v1.0 aborted on them.
- Signals must be finite numbers; `nan`, `inf` and values that overflow to infinity (`1e999`) are rejected with the line number.
- Input error messages give the file and the data-line number, and **nothing is written**, so an existing report stays (RULE-066/067).

**Not migrated:**
- The duplicate-row console warning (RULE-053). It stopped at the first duplicate and reported a list line number; duplicates are still counted twice, as before. It can return as a structured warning if the Phase 4 CLI gets a warnings channel.
- The `testebarra` pre-scan and the line pre-count (lines 96–145). These existed only to size Fortran arrays and detect `/`.

## Legacy facts found by running the oracle

These were confirmed live and are pinned in `test_oracle_live.py`. They correct or extend `BUSINESS_RULES.md`:
1. **RULE-051:** a one-token GFAG line makes v1.0 **abort** ("Error reading gfags data file"); the rule card said the pairing silently shifts. The default mode reports the line number.
2. **RULE-048:** a blank line between data lines is reported with the *following* line number, and a trailing blank line also aborts.
3. **RULE-072:** −0.0 prints as `0.0000`, never `-0.0000`. ifort rounds exact binary ties to even (0.125 → `0.12`, 0.03125 → `0.0312`, verified on the binary), which is what Python's `%f` does.
4. **RULE-003:** groups with m = 0 print H1/H2 as `0.0000`, and m = 1 prints `NaN`.
5. **RULE-052:** the real GFAG order is order of first appearance (Apoptosis, Base_excision_repair, Chromosome_stability, …), not size order.
6. Also confirmed live:
   - the probe-row `nint` weighting (first and last rows at half weight);
   - non-monotone per-rank flags;
   - the slash warning and its "Abort (y/n)?" prompt;
   - rejection of a −1e9 signal;
   - Ensembl idmodes falling back to the symbol list.

## Effect of Q2d on real data (for reviewers)

On the sample data, the default-mode p-values are noticeably **more extreme** than v1.0's.

| GFAG | v1.0 p_N (3 runs) | v2 p_N |
|---|---|---|
| Apoptosis | 0.047–0.051 | 0.023 |
| Genetic_plasticity | 0.039–0.043 | 0.024 |

Base_excision_repair and Recombinational_repair become `#`.

This follows from Q2d. The null now samples per-gene means (20,136 distinct genes from the 54,613 probes). Averages vary less than the single probe rows v1.0 drew, so the null distribution is narrower. With these p-values, v1.0's per-rank rule would flag the same two GFAGs, so the change comes from the null, not from BH. The new null matches how the observed statistic is computed, which is why the reviewer marked RULE-005 wrong. Scientific users should still know that results shift. Details are in `analysis/viacomplex/phase1-diff.md`.

## Versions

| Component | Version | Support ends | Source, date | Status |
|---|---|---|---|---|
| Python | 3.15.2 | 2031-10-31 | endoflife.date, 2026-11-26 (brief §2) | supported |
| NumPy | 2.5.5 | 2028-06-22 | endoflife.date and PyPI, 2026-11-26 | supported |
| pytest (dev) | 9.2.0 | none published | PyPI, 2026-11-26 | supported |
| hatchling (build) | unpinned | none published | PyPI | build backend only |
| uv | 0.13.10 | n/a | local | toolchain |

SciPy and matplotlib aren't needed until Phase 3.

## Follow-ups for the next modules

- **Phase 2 (landsub/landtop)** reuses `viacomplex.io.read_expression` for the expression file, so RULE-054 (one-sample files) has to be added there: `read_expression` currently requires four fields. Gene means (`stats._gene_means`) should move to a shared module rather than be duplicated.
- **Phase 4 CLI:** `cli.build_parser` already uses subcommands, so `land` and `landtop` slot in beside `stat`. The `set`-session defaults (RULE-062) become option defaults.
- **Open questions Q6–Q11 in the brief.** Q11 (licence) blocks publishing the package; `pyproject.toml` says `TBD`.
- The architecture review's remaining findings are listed below.

## Architecture review

The architecture-critic agent reviewed the code (17 findings). Applied:

| # | Severity | Finding | Fix |
|---|---|---|---|
| 1 | HIGH | Writing the report had no error handling, ran only after the full computation, and truncated the old file first | `--statfile` is checked before any work: not a directory, its directory exists and is writable (exit 2). The report goes to a temporary file in the same directory, then fsync and `os.replace`. A write `OSError` gives a clean message, exit 1, and leaves the previous report intact. 4 tests added. |
| 4 | MEDIUM | `1e999` got through as `inf` | `_real` rejects non-finite values; 3 tests added |
| 8 | MEDIUM | `--comp` turned on the hidden compat flag by abbreviation | `allow_abbrev=False`; 1 test added |
| 9 | LOW | A hard link to an input got past the overwrite guard | `os.path.samefile` check added; 1 test added |

**Raised with the approver, because these change decided behaviour (brief §7):**
- **#2 (MEDIUM): undefined bootstrap replicates bias p downward.** NaN replicates stay in the `nboot+1` denominator, and `#` uses `1−p`, which counts ties and NaN replicates as evidence of a decrease. The proposal is to condition on defined replicates, with separate upper and lower tails: `p_up = (n_gt+1)/(n_def+1)`, `p_low = (n_lt+1)/(n_def+1)`. This needs a Q2e/Q2f amendment. It only matters when some genes have a zero total in an array; how often that happens in real data hasn't been measured.
- **#6 (MEDIUM): negative signals give meaningless H values that still get flagged.** v1.0 behaviour is kept (SEC-013, undecided). The options are to reject negative input, to mark the affected rows NA, or to warn.
- **#3 (MEDIUM): provenance.** The title still says V.1.0, and the report doesn't record nboot, the null method, the GFAG list, or the package and NumPy versions. NumPy doesn't promise identical random streams across versions, so `--seed` reproduces a run only on the same NumPy. The fix is additive footer lines; changing the title changes the RULE-072 layout, so it needs a decision.

**Deferred, with reasons:**
- #5: stars for values ≥ 1e7 in F10.2. Default mode should widen like names do; this is small and goes with #3's layout decision.
- #7: exact NumPy pin. Relax to `>=2.5,<3` when Phase 3 adds SciPy and matplotlib; until then `uv.lock` and the pin agree.
- #10: tie decisions depend on summation order (Python sequential vs NumPy pairwise). Real data rarely produces exact repeats; revisit if Q2e changes under #2.
- #11: error messages give data-line numbers, not editor line numbers. This was pinned by the tests to match v1.0's numbering; the wording could add the file line.
- #12: `;` or a leading `=` in names breaks or injects into the spreadsheet columns. This goes with the Phase 4 input hardening (SEC items).
- #13: the FDR columns show per-rank thresholds while the flags come from step-up. Adding a glossary line changes the layout, so it goes with #3.
- #14: the placeholder gene `-` (14,085 sample probes) becomes one entry in the null pool. The effect is negligible; document it, or add an exclusion option later.
- #15: the oracle tests fail without the 2009 binary, by design until Phase 4 retires it. Add an `oracle` marker for CI then.
- #16: `requires-python >=3.15` (the brief's Q1 choice), an unpinned hatchling, the `src/main` layout testing the source tree instead of the wheel (the wheel does contain the 7 `.ini` files), and the licence (TBD, Q11).
- #17: nits (a redundant `__future__` import, `--help` exiting through `SystemExit`, mutable fields in frozen dataclasses, no duplicate-row warning).

Checked and fine by the reviewer: compat does not leak into default mode, chunking leaves the random stream unchanged, BH, the `alpha = 0` guard and the tie ranks are correct, and the timings are fine (3.4 s for 394 rows and 24 s for 3,000 rows, at nboot 100000).

## Later amendments (approver's decisions, 2026-11-28)

These change default-mode behaviour after Phase 1 closed; `--compat-v1` is unchanged, and so is the 2009 comparison (`compare.py` 80/80).
- **Bootstrap (D-51, amends Q2e/Q2f):** p-values are conditioned on draws with a defined statistic. `*` uses `p_up = (n_above+1)/(n_def+1)`; `#` uses a separate `p_low = (n_below+1)/(n_def+1)`, not 1 − p. p is NA when fewer than min(100, nboot) draws are defined. `stat.csv` keeps v1.0's columns plus a glossary line about `#`. On the sample data nothing changes, because every draw is defined.
- **Negative signals rejected (D-52).**
- **Duplicate (group, gene) rows count once (D-53, RULE-053 reviewed),** with a warning.
- **Report title says V.2.0 (D-48).**
- **Tests:** the test-engineer updated 25 tests and added more. The suite has **374 tests**, still 44 equivalence cases, and 12 mutations of the new rules were all caught.
