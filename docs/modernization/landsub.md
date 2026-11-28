# Transformation notes: landsub → `viacomplex.network` + `viacomplex.land` (Phase 2)

- **Date:** 2026-11-27
- **Legacy:** `legacy/viacomplex/landsub.f90` (609 lines). Its network parsing is duplicated in `landtop.f90:61-265`; landtop is the next module and will reuse `viacomplex.network`.
- **Target:** Python 3.15, 487 lines:
  - `../src/viacomplex/network.py`: Medusa and Pajek readers, shared with landtop.
  - `../src/viacomplex/land.py`: model join, node signals, point sets, record log.
  - `../src/viacomplex/land_cli.py`: the `viacomplex-land land` command.
- **Packaging:** a second distribution, `viacomplex-land`, in the `viacomplex` namespace. It depends on Phase 1's `viacomplex` (`../statsub`) for `io.read_expression`.
- **No approval gates:** Joao asked on 2026-11-27 that Phases 2–4 run without them. Every judgement call is in `analysis/viacomplex/DECISIONS.md` (D-01 to D-26 cover this phase).

> **Layout note (2026-11-28):** the six distributions were merged into one package, `viacomplex` (DECISIONS.md D-55). Source paths below point to `modernized/viacomplex/src/viacomplex/`; line numbers are from before later edits and are approximate.

## How equivalence was proven

- **Oracle:** v1.0's `land` only draws figures, so the oracle is an **instrumented gfortran rebuild** of v1.0.
  - DISLIN is replaced by stubs that dump the exact points `landsub` hands to `landdata`.
  - It carries 4 behaviour-neutral patches, described in `analysis/viacomplex/BASELINE.md`.
  - `analysis/viacomplex/oracle/instrumented/build.sh` rebuilds it from the untouched legacy sources.
  - The proof therefore rests on running v1.0's own `landsub` code, compiled by a different compiler.

| Evidence | Result |
|---|---|
| pytest (`uv run pytest`) | **493 passed**, `equivalence cases executed: 128` (live oracle runs, 11 recorded baseline cases, 16 frozen synthetic cases) |
| `compare.py`: instrumented v1.0 vs `viacomplex-land land --compat-v1`, same inputs | **23/23 land cases same**, 38/38 overall with Phase 1. Each land case declares a relative tolerance of 1e-6, because v1.0 computes in 32-bit REAL; the largest difference seen is 1.54e-7. No masks. |
| Default mode vs v1.0 | Identical on all shipped data, because every node matches. Where nodes don't match, default = v1.0 minus the unmatched nodes and their links (Q2i), as pinned by tests. |

The 23 land cases are:
- the built-in model with 2 samples (node, edge, edgenode);
- 1 sample from a 3-column file and from a 4-column file;
- no match at all (entrez IDs);
- the user Medusa network;
- 16 synthetic cases: duplicates and self-loops, partial matches with multi-probe genes, one-sample mode, 40-character IDs, case sensitivity, CRLF and comma separators, random networks, and the built-in model with partial symbol and uniprot data.

**Canary breaks.** Each was applied, the suite run, and the code restored:

| Change | Result |
|---|---|
| Link signal taken from one endpoint instead of the mean | 75 failed |
| Q2i disabled (unmatched nodes kept in default mode) | 60 failed |
| De-duplication keeps the first occurrence | 17 failed |
| Self-loops kept | 35 failed |

`Canary: link signal = one endpoint instead of the mean → 75 tests failed`

The test-engineer also ran 15 deliberate breaks against its own model before the implementation existed; all were caught.

## Mapping

| Behaviour | Legacy (`landsub.f90`) | Target |
|---|---|---|
| Built-in model vs user network (RULE-055) | 64–71, 178–180 | `land_cli.py:97-133` |
| codes.ini column by idmode (RULE-056 → Q2j ID join) | 72–177 | `land.py:20-79` |
| Expression pre-count, `/` check, read (RULE-047/048/054) | 182–245 | Phase 1 `io.read_expression(samples=1|2)` |
| Network format detection (RULE-057/058) | 247–266, 377–381 | `network.py:68-80` |
| Medusa read and validation (RULE-059) | 267–322 | `network.py:83-104` |
| Pajek read (RULE-060) | 324–376 | `network.py:107-153` |
| Per-node probe mean, unmatched nodes (RULE-009 → Q2i) | 405–458 | `land.py:82-105`, `land.py:108-131` |
| Edge de-duplication, self-loops (RULE-010) | 466–502 | `network.py:172-178` |
| Edge endpoints must be nodes (RULE-061) | 504–524 | `network.py:156-169` |
| Link midpoints and signals (RULE-011) | 526–536 | `land.py:108-131` |
| Build mode node/edge/edgenode (RULE-012) | 550–578 | `land.py:108-131` |
| file_rec.log (RULE-068) | 580–602 | `land.py:142-160` |
| Errors end the run with no output (RULE-066) | throughout, label 7777 | `land_cli.py:62-133` |

### Representative behaviour side by side: links, endpoint validation, midpoints

`diff -y --width=160 <(sed -n '504,536p' legacy/viacomplex/landsub.f90) <(sed -n '108,+27p' ../src/viacomplex/land.py)`

The endpoint check moved into `network.py:_build`, where it runs before de-duplication and reports the edge's file line.

```
        !links numerados                                                      | def landscape_points(network: Network, gene_ids, expr: Expression, *, samples
        do i=1,nlinks                                                         |                      build: str = "edgenode", compat_v1: bool = False) -> Lan
            band1=0                                                           |     """Points handed to the landscape grid: nodes, link midpoints or both (RU
            band2=0                                                           |     if build not in BUILDS:
            do j=1,nnodes                                                     |         raise ValueError(f"build must be one of {', '.join(BUILDS)}")
                if(linklist(i,1).eq.nodelist(j))then                          |     if len(gene_ids) != len(network.nodes):
                ed_n(i,1)=j                                                   |         raise ValueError("one gene ID per network node is required")
                band1=1                                                       |     exp, ctr, matched = _node_signals(gene_ids, expr, samples)
                endif                                                         |     keep = np.ones(len(matched), dtype=bool) if compat_v1 else matched   # Q2
                if(linklist(i,2).eq.nodelist(j))then                          |     nodes = np.flatnonzero(keep)
                ed_n(i,2)=j                                                   |     links = np.array([l for l in network.links if keep[l[0]] and keep[l[1]]],
                band2=1                                                       <
                endif                                                         <
            enddo                                                             <
            if(band1.eq.0.or.band2.eq.0)then                                  <
                write(displ,'(i5)')i                                          <
                displ=' Error in node-edge correpondence! ...edge line: '//tr <
                print *,displ                                                 <
                goto 7777                                                     <
            endif                                                             <
        enddo                                                                 <

        !converge links e coordenadas dos nodos e sinal do array (sinal médio |     parts = []
        do i=1,nlinks                                                         |     if build in ("node", "edgenode"):
            a=nodecoord(ed_n(i,1),1)+nodecoord(ed_n(i,2),1)                   |         parts.append((network.coords[nodes], exp[nodes], ctr[nodes], "node"))
            b=nodecoord(ed_n(i,1),2)+nodecoord(ed_n(i,2),2)                   |     if build in ("edge", "edgenode"):   # RULE-011
                linkcoord(i,1)=a/2                                            |         a, b = links[:, 0], links[:, 1]
                linkcoord(i,2)=b/2                                            |         parts.append(((network.coords[a] + network.coords[b]) / 2, (exp[a] + 
            a=sigcoord_exp(ed_n(i,1))+sigcoord_exp(ed_n(i,2))                 |                       (ctr[a] + ctr[b]) / 2, "link"))
            b=sigcoord_crt(ed_n(i,1))+sigcoord_crt(ed_n(i,2))                 |     coords = np.concatenate([p[0] for p in parts]).reshape(-1, 2)
                linksig_exp(i)=a/2                                            |     kinds = tuple(k for p in parts for k in [p[3]] * len(p[1]))
                linksig_crt(i)=b/2                                            |     not_found = tuple(gene_ids[i] for i in np.flatnonzero(~matched))
        enddo                                                                 |     return LandscapePoints(coords, np.concatenate([p[1] for p in parts]),
                                                                              >                            np.concatenate([p[2] for p in parts]), kinds, not_
                                                                              >
                                                                              >
                                                                              > def write_points_csv(points: LandscapePoints, path: str | Path) -> None:
                                                                              >     with open(path, "w", newline="") as fh:
```

## Deliberate deviations (default mode)

All of these are logged in `DECISIONS.md`.
- **Q2i (RULE-009):** unmatched nodes and every link touching one are left out (D-12).
- **Q2j (RULE-056):** the model is joined by ORD_NETWORK, validated both ways (D-13).
- **Pajek in `land` (RULE-057):** now read, with the same case-insensitive tags in land and landtop (D-05).
- **Pajek validation (RULE-060):** declared indices 1..N, exact count (D-06). Quoted names are trimmed (D-07).
- **Validation and errors:** duplicate node names are rejected (D-08). Edge endpoint errors give the file line and are checked before de-duplication (D-09).
- **Names and IDs:** no 40- or 20-character truncation (D-11).
- **Record log:** plain wording (D-14). A stale log is removed on a clean run (D-15, revised after the review).
- **Outputs:** checked before work and written atomically (D-17).
- **Expression reading:** the `/` warning, the "Abort (y/n)?" prompt and the uninitialised signals after a slash (RULE-047, SEC-009) are gone; this is Phase 1's reader.

**Not migrated:**
- The commented-out debug dumps (`test_nodes.dat`, `test_edges.dat`, `test_signal.dat`).
- The `'Gene Symbol (HGNC)'` caption rename at line 592, which can never trigger because idmode values are short keys.
- The line pre-counting loops, which only sized Fortran arrays.

## Legacy facts found by running the instrumented build

These are pinned in `test_oracle_live.py`; most extend the rule cards.
1. **RULE-057:** `land` accepts only `*edges`, `*Edges` and `*EDGES`. Mixed case (`*eDGES`) and every Pajek capitalisation fail with "Inconsistent network format".
2. **RULE-059:** a missing `*nodes` section and a `*Nodes` separator both give "Error in network file format" on this build. The card's unassigned `j` makes this build-dependent.
3. **RULE-061:** the error gives the position in the de-duplicated list (file line 5 is reported as "edge line: 2"). An undeclared node used only in a self-loop is never noticed.
4. **Medusa node errors** report the index within the node section, not the file line.
5. **Duplicate node names** are kept as two points; links attach to the last one.
6. **Medusa names in quotes** have the quotes stripped by list-directed input.
7. **`stab_network.net`** quotes `"ATR  "` and `"BAD  "`. Trimmed, the Pajek and Medusa stab files have identical nodes and the same links in the same order.
8. **file_rec.log** cuts IDs at 20 characters (A20). Its wording is "nof found" and "Data analysis plottet at:<landfile>".
9. **On the shipped data** every symbol matches, so no symbol run writes file_rec.log. With entrez IDs all 180 nodes are unmatched and every point is (0, 0).
10. **Compiler fault:** `ViaComplex_cl.f90` reads the command line into itself (`read(input,*) input,…`). ifort tolerates this; gfortran garbles the arguments, so a rebuild with another compiler would not work. This matters for anyone still building v1.0.

## Versions

As in Phase 1: Python 3.15.2, NumPy 2.5.5, pytest 9.2.0, uv 0.13.10, all checked 2026-11-26 (brief §2). gfortran 16.2.1 is used for the oracle only.

## Follow-ups

- **landtop (next):** reuse `network.read_network`. Its open items are RULE-026 (the uninitialised `conta`), RULE-027 (clustering is computed and never used) and RULE-029 (ordered pairs double-weight each TO pair).
- **Phase 3:** consumes `LandscapePoints` (coords, exp, ctr, kind) and adds the figure to `viacomplex-land land`. The landfile name is already accepted.
- **Phase 4:** merge `land_cli` and Phase 1's `cli` into one `viacomplex` command, factoring the shared output checks and atomic writes, which are duplicated for now.

## Architecture review

The architecture-critic agent found **no HIGH (merge-blocking) defects**. It timed the CLI at 2.5 s for a 20k-node, 500k-edge network with a 60k-probe expression file, and built both wheels cleanly.

**Applied:**

| # | Severity | Finding | Fix | Tests |
|---|---|---|---|---|
| 1 | MEDIUM | A failed log write left a replaced points file | Both outputs are staged, then committed log first and points last; nothing changes on failure | yes |
| 2 | MEDIUM | A stale log survived clean runs, and the log directory was required even when no log was needed | The stale log is removed (D-15 revised); writability is checked only when writing | yes |
| 3 | MEDIUM | Unversioned `viacomplex` dependency; exact NumPy pin | D-25 (all three projects) | lock and sync |
| 4 | MEDIUM | Coordinates accepted `1_000` and rejected Fortran `1.0D0`; indices accepted `1_0` | `io.parse_real` (now public) and a strict integer parse | yes |
| 5 | MEDIUM | codes.ini split on whitespace, so an empty cell shifted columns | Tab split, header validation, columns by name (D-23) | yes |
| 6 | MEDIUM | CLI helpers duplicated and drifted (an overwrite made files world-readable) | `viacomplex._cli`, shared by stat and land (D-24); existing permissions are kept | yes |
| 7 | MEDIUM | ID namespaces listed twice | One source (D-26) | existing |
| 8 | MEDIUM | Zero matches exits 0 with no hint | The warning now counts matched nodes and suggests checking `--idmode` or the node names. Exit 0 stays (pinned by tests); Phase 3 must refuse to grid too few points | n/a |
| 9 | MEDIUM | Decisions not logged | Already in DECISIONS.md when the review ran (it read an older copy); D-19 to D-26 added | n/a |
| 10, 11 | LOW | `==` and `hash` raised on array data classes; point arrays writeable | `eq=False`; read-only arrays; `n_nodes` property for Phase 3 | yes |
| 13 | LOW | Unterminated quotes accepted; byte-order mark error | Rejected and ignored respectively | yes |
| 14 | LOW | Log wrong in compat mode; UTF-8 output of latin-1 input | Mode-aware wording, a points-file line, latin-1 | yes |
| 15, 16, 17 | LOW | Silent one-sample mode; a confusing tuple assignment; `--help` didn't return 0 | Mode in the success message; split statement; `_cli.run` returns 0 | yes |

**Not applied:**
- #12, a self-loop-only network is valid with 0 links. This is kept per D-10, since it matches v1.0. Phase 3 rejects empty point sets.
- #13 (part), `%` comments and `*Network` headers in Pajek files. v1.0 rejected them too; this is a possible future extension.

`viacomplex._cli` also moved Phase 1's CLI onto the shared helpers, and Phase 1's 333 tests still pass. After the fixes, `compare.py` still reports 38/38 same.
