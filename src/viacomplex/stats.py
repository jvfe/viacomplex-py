"""GFAG activity and diversity statistics with a bootstrap null and FDR flags.

Two behaviours, chosen by `compat_v1`:

* default: the corrected v2 behaviour decided in MODERNIZATION_BRIEF §7 (Q2a-Q2h, Q5);
* compat_v1: v1.0's output, defects included, used only to prove equivalence with the
  2009 binary (Q4). Compat-only branches are marked "v1:".

Rules: RULE-001 (gene matching and probe means), RULE-002 (N_alpha), RULE-003 (H_alpha),
RULE-004/005/006 (bootstrap null and p-values), RULE-007 (ORD), RULE-008 (FDR and SIG),
RULE-052 (groups), RULE-053 (duplicate rows), RULE-072/073 (summary counts, not-found list).
"""

from __future__ import annotations

import math
import secrets
from collections.abc import Callable, Sequence
from dataclasses import dataclass, field

import numpy as np

from viacomplex.io import Expression

NAN = math.nan
LEGACY_ID_WIDTH = 40          # v1: every ID and group name was a CHARACTER(40)
MIN_DEFINED = 100             # fewer defined bootstrap draws than this: p is NA
_DRAWS_PER_CHUNK = 2_000_000  # bootstrap draws held in memory at once


@dataclass(frozen=True)
class GfagRow:
    """One GFAG's line of the report. Undefined values are NaN, with SIG 'NA'."""

    name: str
    genes: int        # rows of the GFAG list for this group (M)
    m_alpha: int      # rows whose gene was found in the array (m)
    n_alpha1: float   # summed mean signal, array 1
    n_alpha2: float   # summed mean signal, array 2
    h_alpha1: float   # normalised Shannon diversity, array 1
    h_alpha2: float   # normalised Shannon diversity, array 2
    n_alpha: float    # relative activity N1/(N1+N2)
    h_alpha: float    # relative diversity H1/(H1+H2)
    p_n: float
    p_h: float
    fdr_n_low: float
    fdr_n_high: float
    fdr_h_low: float
    fdr_h_high: float
    ord_n: float
    ord_h: float
    sig_n: str
    sig_h: str
    p_n_low: float = NAN   # lower-tail p behind '#' (default mode; v1 used 1 - p)
    p_h_low: float = NAN
    n_def_n: int = 0       # bootstrap draws with a defined statistic (the p denominator - 1)
    n_def_h: int = 0


@dataclass(frozen=True)
class StatResult:
    rows: list[GfagRow]
    n_probes: int                     # expression data lines
    n_gfag_rows: int                  # GFAG list data lines
    n_matched: int                    # GFAG list rows whose gene was found (RULE-072)
    not_found: list[tuple[str, str]]  # (group, gene) per unmatched row, in file order (RULE-073)
    seed: int                         # reproduces the bootstrap (Q2c)
    compat_v1: bool = False
    duplicates: list[tuple[str, str]] = field(default_factory=list)   # (group, gene) rows ignored (RULE-053)


@dataclass(frozen=True)
class _Group:
    name: str
    values: list[tuple[float, float]]   # mean signals of each list row; (0, 0) when not found
    m: int


@dataclass(frozen=True)
class _Tests:
    """Per-group p-values, ranks, FDR thresholds and flags of one statistic."""

    p: np.ndarray
    ord: np.ndarray
    low: np.ndarray
    high: np.ndarray
    sig: list[str]


def analyze(expr: Expression, gfag_rows: Sequence[tuple[str, str]], *, nboot: int = 5000,
            fdrcut: float = 0.05, seed: int | None = None, compat_v1: bool = False) -> StatResult:
    """Score every GFAG of `gfag_rows` against the expression matrix."""
    if nboot < 1:
        raise ValueError("nboot must be at least 1")
    if not 0.0 <= fdrcut <= 1.0:
        raise ValueError("fdrcut must be between 0 and 1")
    if not compat_v1 and expr.signals.size and (expr.signals < 0).any():
        # N_alpha and Shannon diversity treat signals as amounts; negative values make the
        # shares meaningless (Phase 1 decision, 2026-11-28). Use intensities, not log ratios.
        raise ValueError("signals must be non-negative (intensities, not log ratios)")
    if seed is None:
        seed = secrets.randbits(63)
    rng = np.random.default_rng(seed)

    if compat_v1:   # v1: IDs and names cut to 40 characters, groups case-sensitive (RULE-001/052)
        id_key = group_key = _legacy_text
        rows = [(_legacy_text(g), _legacy_text(gene)) for g, gene in gfag_rows]
    else:           # Q5: full IDs; Q2h: group names are case-insensitive
        id_key, group_key = _identity, str.casefold
        rows = list(gfag_rows)

    means = _gene_means(expr, id_key)
    duplicates: list[tuple[str, str]] = []
    if not compat_v1:   # RULE-053 (reviewed: count once): a repeated (group, gene) row is ignored
        seen, kept = set(), []
        for group, gene in rows:
            key = (group_key(group), id_key(gene))
            if key in seen:
                duplicates.append((group, gene))
            else:
                seen.add(key)
                kept.append((group, gene))
        rows = kept
    groups, not_found = _groups(rows, means, id_key, group_key)
    n_matched = len(rows) - len(not_found)

    observed = [_observed(g, compat_v1) for g in groups]
    if compat_v1:   # v1: probe rows drawn by nint(r*(N-1)+1) (RULE-004/005)
        pool = expr.signals
        draw = _legacy_row_draw(rng, len(pool))
    else:           # Q2c/Q2d: genes drawn uniformly from all distinct array genes
        pool = np.array(list(means.values()), dtype=np.float64).reshape(-1, 2)
        draw = _uniform_draw(rng, len(pool))
    p_n, p_h, pl_n, pl_h, nd = _bootstrap(groups, observed, pool, draw, nboot, compat_v1)

    if compat_v1:
        tn, th = _rank_legacy(p_n, fdrcut), _rank_legacy(p_h, fdrcut)
    else:
        tn, th = _rank_bh(p_n, fdrcut, pl_n), _rank_bh(p_h, fdrcut, pl_h)

    out = []
    for i, (g, (n1, n2, h1, h2, n_alpha, h_alpha)) in enumerate(zip(groups, observed)):
        out.append(GfagRow(
            name=g.name, genes=len(g.values), m_alpha=g.m, n_alpha1=n1, n_alpha2=n2,
            h_alpha1=h1, h_alpha2=h2, n_alpha=n_alpha, h_alpha=h_alpha,
            p_n=float(tn.p[i]), p_h=float(th.p[i]),
            fdr_n_low=float(tn.low[i]), fdr_n_high=float(tn.high[i]),
            fdr_h_low=float(th.low[i]), fdr_h_high=float(th.high[i]),
            ord_n=float(tn.ord[i]), ord_h=float(th.ord[i]), sig_n=tn.sig[i], sig_h=th.sig[i],
            p_n_low=float(pl_n[i]), p_h_low=float(pl_h[i]),
            n_def_n=int(nd[i, 0]), n_def_h=int(nd[i, 1])))
    return StatResult(out, len(expr.gene_ids), len(rows), n_matched, not_found, seed, compat_v1,
                      duplicates)


# --------------------------------------------------------------------------- inputs to groups
def _identity(s: str) -> str:
    return s


def _legacy_text(s: str) -> str:
    return s[:LEGACY_ID_WIDTH]


def _gene_means(expr: Expression, id_key: Callable[[str], str]) -> dict[str, tuple[float, float]]:
    """RULE-001: each gene's signal is the mean over all of its probes (exact ID match).
    Sums run in file order, as in v1.0, so printed values agree to the last digit."""
    sums: dict[str, list[float]] = {}
    for gene, (a, b) in zip(expr.gene_ids, expr.signals.tolist()):
        acc = sums.setdefault(id_key(gene), [0.0, 0.0, 0])
        acc[0] += a
        acc[1] += b
        acc[2] += 1
    return {g: (a / n, b / n) for g, (a, b, n) in sums.items()}


def _groups(rows, means, id_key, group_key):
    """RULE-052: groups in order of first appearance, shown under their first spelling.
    RULE-053: in default mode duplicate rows were already removed by analyze() (count once);
    compat_v1 keeps them, so they count twice as in v1.0. RULE-001: a gene missing from the array adds
    (0, 0) and does not count towards m. RULE-073: one not-found entry per such row."""
    members: dict[str, tuple[str, list[tuple[float, float]], list[int]]] = {}
    not_found = []
    for group, gene in rows:
        name, values, m = members.setdefault(group_key(group), (group, [], [0]))
        found = means.get(id_key(gene))
        if found is None:
            values.append((0.0, 0.0))
            not_found.append((name, gene))
        else:
            values.append(found)
            m[0] += 1
    return [_Group(name, values, m[0]) for name, values, m in members.values()], not_found


# --------------------------------------------------------------------------- observed statistics
def _ieee_div(a: float, b: float) -> float:
    """a / b with IEEE semantics (NaN or ±Infinity instead of ZeroDivisionError)."""
    if b != 0:
        return a / b
    if a == 0 or math.isnan(a):
        return NAN
    return math.copysign(math.inf, a) * math.copysign(1.0, b)


def _plnp_sum(values: Sequence[float], total: float) -> float:
    """Σ p·ln p over the shares p = v/total that are > 0 (RULE-003)."""
    s = 0.0
    for v in values:
        p = _ieee_div(v, total)
        if p > 0:
            s += p * math.log(p)
    return s


def _observed(g: _Group, compat_v1: bool) -> tuple[float, float, float, float, float, float]:
    """(N1, N2, H1, H2, N_alpha, H_alpha) of one group (RULE-002, RULE-003)."""
    n1 = n2 = 0.0
    for a, b in g.values:
        n1 += a
        n2 += b
    s1 = _plnp_sum([a for a, _ in g.values], n1)
    s2 = _plnp_sum([b for _, b in g.values], n2)
    if compat_v1:
        # v1: m = 0 gives H = 0; m = 1 gives -0/ln 1 = NaN; a zero total gives a valid-looking H.
        h1, h2 = (_ieee_div(-s1, math.log(g.m)), _ieee_div(-s2, math.log(g.m))) if g.m > 0 else (0.0, 0.0)
        return n1, n2, h1, h2, _ieee_div(n1, n1 + n2), _ieee_div(h1, h1 + h2)
    # Q2a: N is undefined when N1 + N2 = 0. Q2b: H is undefined when m <= 1 or a total is 0.
    n_alpha = NAN if n1 + n2 == 0 else n1 / (n1 + n2)
    if g.m <= 1:
        h1 = h2 = NAN
    else:
        h1 = NAN if n1 == 0 else -s1 / math.log(g.m)
        h2 = NAN if n2 == 0 else -s2 / math.log(g.m)
    h_alpha = NAN if math.isnan(h1 + h2) or h1 + h2 == 0 else h1 / (h1 + h2)
    return n1, n2, h1, h2, n_alpha, h_alpha


# --------------------------------------------------------------------------- bootstrap null
Draw = Callable[[int, int], np.ndarray]   # (replicates, m) -> row indices into the pool


def _uniform_draw(rng: np.random.Generator, n: int) -> Draw:
    return lambda reps, m: rng.integers(0, n, size=(reps, m))


def _legacy_row_draw(rng: np.random.Generator, n: int) -> Draw:
    # v1: nint(r*(N-1)+1) with r in [0, 1): the first and last rows get half weight (RULE-004).
    return lambda reps, m: np.floor(rng.random((reps, m)) * (n - 1) + 0.5).astype(np.intp)


def _sample_stats(sample: np.ndarray, m: int, compat_v1: bool) -> tuple[np.ndarray, np.ndarray]:
    """N and H of each replicate; `sample` has shape (replicates, m, 2)."""
    with np.errstate(divide="ignore", invalid="ignore"):
        totals = sample.sum(axis=1)                                  # (reps, 2)
        shares = sample / totals[:, None, :]
        plnp = np.zeros_like(shares)
        np.multiply(shares, np.log(shares, where=shares > 0, out=np.zeros_like(shares)),
                    where=shares > 0, out=plnp)
        h = -plnp.sum(axis=1) / math.log(m)                          # (reps, 2)
        n_bt = totals[:, 0] / (totals[:, 0] + totals[:, 1])
        if not compat_v1:   # same undefined cases as the observed statistic (Q2a/Q2b)
            h = np.where((totals == 0) | (m <= 1), np.nan, h)
            n_bt = np.where(totals[:, 0] + totals[:, 1] == 0, np.nan, n_bt)
        h_bt = h[:, 0] / (h[:, 0] + h[:, 1])
        if not compat_v1:
            h_bt = np.where(h[:, 0] + h[:, 1] == 0, np.nan, h_bt)
    return n_bt, h_bt


def _bootstrap(groups, observed, pool, draw: Draw, nboot: int, compat_v1: bool):
    """RULE-005/006: for each group, draw m units nboot times.

    Default (Q2e as amended on 2026-11-28): p-values are conditioned on the *defined* draws,
    since a draw with an undefined statistic (a zero total) is no evidence either way:
      p_up  = (draws above the observed value + 1) / (defined draws + 1)   → '*'
      p_low = (draws below the observed value + 1) / (defined draws + 1)   → '#'
    NaN when the observed value is undefined or fewer than MIN_DEFINED draws are defined.
    v1: p = count(above)/nboot over all draws, so an undefined observed value gives p = 0."""
    p_n, p_h, pl_n, pl_h = (np.full(len(groups), np.nan) for _ in range(4))
    nd = np.zeros((len(groups), 2), dtype=np.int64)
    for i, (g, obs) in enumerate(zip(groups, observed)):
        obs_n, obs_h = obs[4], obs[5]
        gt = np.zeros(2, dtype=np.int64)
        lt = np.zeros(2, dtype=np.int64)
        defined = np.zeros(2, dtype=np.int64)
        if g.m > 0 and not (math.isnan(obs_n) and math.isnan(obs_h)):
            chunk = max(1, min(nboot, _DRAWS_PER_CHUNK // g.m))
            for start in range(0, nboot, chunk):
                reps = min(chunk, nboot - start)
                n_bt, h_bt = _sample_stats(pool[draw(reps, g.m)], g.m, compat_v1)
                for k, (bt, o) in enumerate(((n_bt, obs_n), (h_bt, obs_h))):
                    gt[k] += int(np.count_nonzero(bt > o))
                    lt[k] += int(np.count_nonzero(bt < o))
                    defined[k] += int(np.count_nonzero(~np.isnan(bt)))
        # n_def is reported only where the observed statistic exists (0 otherwise)
        nd[i] = [defined[0] if not math.isnan(obs_n) else 0, defined[1] if not math.isnan(obs_h) else 0]
        if compat_v1:
            p_n[i], p_h[i] = gt[0] / nboot, gt[1] / nboot
            continue
        for k, (o, up, low) in enumerate(((obs_n, p_n, pl_n), (obs_h, p_h, pl_h))):
            if not math.isnan(o) and defined[k] >= min(MIN_DEFINED, nboot):
                up[i] = (gt[k] + 1) / (defined[k] + 1)
                low[i] = (lt[k] + 1) / (defined[k] + 1)
    return p_n, p_h, pl_n, pl_h, nd


# --------------------------------------------------------------------------- ranks and flags
def _ranks(p: np.ndarray, alpha: float):
    """RULE-007/008 over the defined p-values: ORD is the ascending rank (ties take the largest),
    the descending rank is G + 1 minus the smallest tied ascending rank.
    FDR low = alpha·ORD/G, FDR high = 1 - alpha·desc/G. Undefined rows get NaN."""
    valid = ~np.isnan(p)
    ps = np.sort(p[valid])
    big_g = len(ps)
    asc = np.full(len(p), np.nan)
    desc = np.full(len(p), np.nan)
    asc[valid] = np.searchsorted(ps, p[valid], side="right")
    desc[valid] = big_g - np.searchsorted(ps, p[valid], side="left")
    low = (alpha * asc) / big_g if big_g else asc
    high = 1 - (alpha * desc) / big_g if big_g else desc
    return valid, ps, asc, low, high


def _step_up_cutoff(sorted_p: np.ndarray, alpha: float) -> float:
    """Benjamini-Hochberg: the largest p_(k) with p_(k) <= k·alpha/G, or -inf if none."""
    big_g = len(sorted_p)
    k = np.arange(1, big_g + 1, dtype=np.float64)
    passing = np.nonzero(sorted_p <= (k * alpha) / big_g)[0]
    return float(sorted_p[passing[-1]]) if len(passing) and alpha > 0 else -math.inf


def _rank_bh(p: np.ndarray, alpha: float, p_low: np.ndarray) -> _Tests:
    """Q2f (amended 2026-11-28): '*' marks rows BH rejects on the upper-tail p, '#' rows BH
    rejects on the lower-tail p, each over the G defined rows; '*' wins if both apply.
    Q2a/Q2b: 'NA' rows. ORD and the FDR columns keep their definitions on p."""
    valid, ps, asc, low, high = _ranks(p, alpha)
    star_cut = _step_up_cutoff(ps, alpha)
    hash_cut = _step_up_cutoff(np.sort(p_low[valid]), alpha)
    sig = []
    for i, (pv, pl) in enumerate(zip(p.tolist(), p_low.tolist())):
        if not valid[i]:
            sig.append("NA")
        elif pv <= star_cut:
            sig.append("*")
        elif pl <= hash_cut:
            sig.append("#")
        else:
            sig.append("NS")
    return _Tests(p, asc, low, high, sig)


def _rank_legacy(p: np.ndarray, alpha: float) -> _Tests:
    """v1 (RULE-008): each row against its own rank's threshold, strict: '*' if p < FDR low,
    '#' if p > FDR high. Not monotone in p."""
    _, _, asc, low, high = _ranks(p, alpha)
    sig = ["*" if pv < lo else "#" if pv > hi else "NS"
           for pv, lo, hi in zip(p.tolist(), low.tolist(), high.tolist())]
    return _Tests(p, asc, low, high, sig)
