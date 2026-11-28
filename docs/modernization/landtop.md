# Transformation notes: landtop → `viacomplex.topology` (Phase 2)

- **Date:** 2026-11-27
- **Legacy:** `legacy/viacomplex/landtop.f90` (410 lines).
  - Lines 61–265 are network parsing, a copy of landsub's. It is now `viacomplex.network`, migrated with landsub.
  - Lines 266–406 compute degree, topological overlap and the landscape points.
- **Target:** Python 3.15 with SciPy 1.18.1, 160 lines.
  - `../src/viacomplex/topology.py`.
  - `../src/viacomplex/landtop_cli.py`, the `viacomplex-landtop [network|gmmodel] --points out.csv` command.
- **Packaging:** a third distribution in the `viacomplex` namespace (D-19).
- **No approval gates** (Joao, 2026-11-27). Decisions are in `analysis/viacomplex/DECISIONS.md`: D-19 to D-22, D-20a and D-27.

> **Layout note (2026-11-28):** the six distributions were merged into one package, `viacomplex` (DECISIONS.md D-55). Source paths below point to `modernized/viacomplex/src/viacomplex/`; line numbers are from before later edits and are approximate.

## How equivalence was proven

- **Oracle:** the same instrumented v1.0 build as landsub (`analysis/viacomplex/BASELINE.md`, Phase 2).
- **What it compares:** the stub for `landdata_top` dumps every point landtop hands to the plotter.

| Evidence | Result |
|---|---|
| pytest (`uv run pytest`) | **271 passed**, `equivalence cases executed: 63` |
| `compare.py`: instrumented v1.0 vs `viacomplex-landtop --compat-v1` | **12/12 landtop cases same**, 50/50 overall. Relative tolerance 1e-6 for v1.0's 32-bit REAL; the largest difference is 1.06e-7. No masks. |
| Default mode vs v1.0 | Same values; each pair is written once instead of twice (brief Q5, RULE-029). Pinned by `test_rule029_q5_default.py`: default = compat restricted to i < j. |

The 12 cases are:
- the built-in model, `stab_network.dat` and `stab_network.net` (9150 points each in compat mode);
- 9 synthetic networks: a triangle with a pendant, a star, K5, two components plus an isolated node, duplicates and self-loops, two Pajek variants, self-loops only (0 points in both), and a random network of 40 nodes.

**Canary breaks.** Each was applied, the suite run, and the code restored:

| Change | Result |
|---|---|
| min(k_i, k_j) → max in the TO denominator | 67 failed |
| `− a_ij` dropped from the denominator | 75 failed |
| Q5 off (default mode keeps both copies) | 10 failed |

`Canary: min degree → max degree in the TO denominator → 67 tests failed`

The test-engineer also caught all 15 breaks it tried against its own model.

## Mapping

| Behaviour | Legacy (`landtop.f90`) | Target |
|---|---|---|
| Network input, formats, de-duplication, validation (RULE-010, 058–061) | 61–265 | `viacomplex.network` (landsub) |
| Link midpoints | 270–277 | not needed: landtop's points are pair midpoints |
| Degree (RULE-025) | 278–291 | `topology.py:37-51` |
| Neighbour lists, links among neighbours (RULE-026) | 292–324 | not migrated (D-21); neighbours come from the adjacency |
| Link matrix `ligmat`, clustering (RULE-027) | 325–349 | not migrated (D-21) |
| Topological overlap (RULE-028) | 351–380 | `topology.py:54-80` |
| TO landscape points (RULE-029) | 381–405 | `topology.py:83-95` |
| `landtop gmmodel` dispatch | `ViaComplex_cl.f90:81-87` | `landtop_cli.py:44-59` |

### Representative behaviour side by side: topological overlap

`diff -y --width=160 <(sed -n '351,380p' legacy/viacomplex/landtop.f90) <(sed -n '54,84p' ../src/viacomplex/topology.py)`

v1.0 loops over every ordered pair and counts shared neighbours by comparing neighbour lists, which is O(n²·k²) time and an n×n matrix. The new code takes the shared-neighbour counts from the sparse product A·A, keeps only the pairs that overlap, and uses the same formula.

```
!calcula o overlap topológico da matriz de correlação , "topmat(i,j)"         | def overlap_pairs(network: Network) -> tuple[np.ndarray, np.ndarray]:
relog=1                                                                       |     """RULE-028: every ordered pair i != j with TO > 0, in row-major order (i
allocate(topmat(nnodes,nnodes))                                               |     TO = (l_ij + a_ij) / (min(k_i, k_j) + 1 - a_ij), l_ij = shared neighbours
do i=1,nnodes                                                                 |     a = adjacency(network)
    do j=1,nnodes                                                             |     k = np.asarray(a.sum(axis=1)).ravel().astype(np.float64)
    conta=0                                                                   |     shared = (a @ a).tocoo()
    if(i.ne.j)then                                                            |     linked = a.tocoo()
        do m=1,conec(i)                                                       |     # union of pairs with a shared neighbour or a direct link, off the diagon
            do n=1, conec(j)                                                  |     rows = np.concatenate([shared.row, linked.row])
                if(ncviz(i,m).eq.ncviz(j,n))then                              |     cols = np.concatenate([shared.col, linked.col])
                    conta=conta+1                                             |     l_vals = np.concatenate([shared.data, np.zeros(len(linked.data), dtype=sh
                endif                                                         |     a_vals = np.concatenate([np.zeros(len(shared.data), dtype=np.int64), link
            enddo                                                             |     off = rows != cols
        enddo                                                                 |     rows, cols, l_vals, a_vals = rows[off], cols[off], l_vals[off], a_vals[of
        if(conec(i).lt.conec(j))then                                          |     order = np.lexsort((cols, rows))
        kt=conec(i)                                                           |     rows, cols, l_vals, a_vals = rows[order], cols[order], l_vals[order], a_v
        else                                                                  |     # merge the two contributions of each pair
        kt=conec(j)                                                           |     keys = rows.astype(np.int64) * len(k) + cols
        endif                                                                 |     first = np.ones(len(keys), dtype=bool)
        teta=0                                                                |     first[1:] = keys[1:] != keys[:-1]
        do p=1,nlinks                                                         |     idx = np.cumsum(first) - 1
            if((i.eq.ed_n(p,1)).and.(j.eq.ed_n(p,2)))teta=teta+1              |     l_ij = np.bincount(idx, weights=l_vals).astype(np.float64)
            if((j.eq.ed_n(p,1)).and.(i.eq.ed_n(p,2)))teta=teta+1              |     a_ij = np.bincount(idx, weights=a_vals).astype(np.float64)
        enddo                                                                 |     i, j = rows[first], cols[first]
        topmat(i,j)=(conta+teta)/(kt+1-teta)                                  |     to = (l_ij + a_ij) / (np.minimum(k[i], k[j]) + 1 - a_ij)
    else                                                                      |     keep = to > 0
    topmat(i,j)=0                                                             |     return np.column_stack([i[keep], j[keep]]).astype(np.intp), to[keep]
    endif                                                                     |
    enddo                                                                     |
enddo                                                                         | def overlap_points(network: Network, *, compat_v1: bool = False) -> OverlapPo
                                                                              >     """RULE-029: a point at the midpoint of every node pair with TO > 0, carr
```

## Deliberate deviations (default mode)

- **One point per pair (brief Q5, RULE-029, D-20).** Default mode writes one point per node pair with TO > 0 (i < j), not one per ordered pair. On the built-in model that's 4575 points instead of 9150. TO is symmetric, so nothing is lost. Phase 3 has to decide how this interacts with the smoothness setting (D-20a).
- **Sparse, blocked computation (D-22).** Same values and order. Working memory is bounded by a 512-row block and points stream to disk: 12.9 s and 0.88 GB for 1.09e8 pairs on a 20k-node network with hubs, where v1.0 needed a dense n×n matrix (SEC-006).
- **Shared network reader.** Medusa and Pajek, with case-insensitive tags. v1.0's landtop accepted `*edges`, `*Edges`, `*vertices` and `*Vertices` only (RULE-058). The reader also carries all of landsub's validation fixes (D-05 to D-11).
- **CLI:** no network argument selects the built-in model; v1.0 printed "Expecting parameter". `gmmodel` still works and takes precedence over a file named `gmmodel`, as in v1.0.
- **Not migrated (D-21):** RULE-026's `kviz` (its counter `conta` was uninitialised for node 1) and RULE-027's clustering coefficient and `ligmat`. v1.0 computed them and never used or printed them.

## Legacy facts found by running the instrumented build

These are pinned in `test_oracle_live.py`.
1. **landtop's error wording differs from land's.** It prints "Error in network format" for fewer than 2 nodes or no edges, where land prints "Error in network file format", although RULE-059 says the code is shared.
2. **A missing or capitalised `*Nodes` separator is nondeterministic** in v1.0, because it reads uninitialised `linha`/`j` (SEC-004). In 15 runs the test-engineer saw "Error in network format", "Error reading nodes/edges … line: N ?", and a gfortran abort allocating about 5e10 bytes. The landsub suite was relaxed to match (D-27).
3. **`*Vertices` with no count:** v1.0 reads N from the next line and fails later. "Error reading pajek format" is never printed.
4. **Node read errors** count nodes, not file lines.
5. **A Pajek edge index above N** surfaces as "Error in node-edge correpondence".
6. **A self-loop-only network** runs to completion and hands 0 points to the plotter.
7. **The three shipped networks are the same graph,** with identical TO for every pair by gene symbol; only node order and coordinates differ.
8. **RULE-058 confirmed:** `*EDGES`, `*eDGES` and `*VERTICES` are rejected by v1.0's landtop.

## Versions

Python 3.15.2, NumPy 2.5.5 and SciPy 1.18.1 (the brief's target table, checked 2026-11-26), pytest 9.2.0. Metadata ranges: `numpy>=2.5,<3`, `scipy>=1.18,<2`; exact versions are kept in `uv.lock` (D-25).

## Follow-ups

- **Phase 3:** grid and plot `OverlapPoints` (raw TO values, no z, RULE-029). Decide D-20a. Refuse empty or too-small point sets.
- **Phase 4:** `viacomplex landtop` replaces `viacomplex-landtop`.

## Architecture review

The architecture-critic agent confirmed the TO arithmetic and found **one HIGH defect**, which was fixed. It cross-checked the TO computation against its own blocked implementation on a 3k-node graph with hubs: identical.

**Applied:**

| # | Severity | Finding | Fix | Tests |
|---|---|---|---|---|
| H1 | HIGH | The CSV writer built Python lists of every row first (about 335 bytes per point), so 20k nodes and 500k edges (1.1e8 points) ran out of memory after minutes of work | Rows are streamed block by block; the same fix was applied to land's points writer | byte-identical output across block sizes |
| M1 | MEDIUM | TO took about 320 bytes per kept point at peak and computed both triangles only to drop one: 160 s and 16.2 GB at that scale | Blocked upper-triangle computation, with the link flag encoded in the A·A sum (D-22): 12.9 s and 0.88 GB, identical output | blocks vs whole |
| M2 | MEDIUM | D-22's memory claim was misleading for dense networks | D-22 restated with measurements; the module docstring says the output approaches n²/4 | n/a |
| L1 | LOW | `adjacency()` counted self-loops in hand-built networks | Filtered | yes |
| L2 | LOW | `OverlapPoints` froze the caller's arrays and validated nothing | It copies, then validates shapes | yes |
| L3 | LOW | Whether the points hold v1.0 duplicates was not recorded | `ordered_pairs` field | yes |
| L4 | LOW | The built-in model also parsed `codes.ini` | `load_builtin_network()` | yes |
| L6 | LOW | No progress, raw `MemoryError`, silent empty output | Counts printed first, a one-line memory error, a warning on 0 points | yes |
| L8 | LOW | Redundant pair keys | Gone with M1 | n/a |

**Not applied:**
- L5, `gmmodel` hides a file of that name. This is kept as in v1.0 and pinned by tests; Phase 4's merged CLI (Q7) is the place to change it, for example with a `--builtin` flag.
- L7, the CSV identifies nodes by index, not name. The header and `write_overlap_csv` docstring say the indices are 0-based in node order; name columns can come with Phase 4.
- L9, the licence (Q11) and build-tool versions. These are open in the brief.
