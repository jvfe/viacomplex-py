"""Shared helpers for the statsub characterization suite (no dependency on the implementation)."""

from __future__ import annotations

import itertools
import math
from dataclasses import dataclass
from pathlib import Path

LEGACY_ENCODING = "latin-1"

# Column layout of a GFAG row in stat.csv (statsub.f90:567-569), split on ';'.
COLS = [
    "GFAG", "GENES", "M_Alpha", "sep1", "N_Alpha1", "N_Alpha2", "H_Alpha1", "H_Alpha2", "sep2",
    "N_Alpha", "P_N", "FDRlo_N", "FDRhi_N", "ORD_N", "SIG_N", "sep3",
    "H_Alpha", "P_H", "FDRlo_H", "FDRhi_H", "ORD_H", "SIG_H",
]
IDX = {name: i for i, name in enumerate(COLS)}
# Columns that do not depend on the bootstrap: compared byte-exact.
DETERMINISTIC = ["GFAG", "GENES", "M_Alpha", "sep1", "N_Alpha1", "N_Alpha2", "H_Alpha1",
                 "H_Alpha2", "sep2", "N_Alpha", "sep3", "H_Alpha"]
# Columns derived from p-values (random in the legacy program).
P_DEPENDENT = ["P_N", "FDRlo_N", "FDRhi_N", "ORD_N", "SIG_N",
               "P_H", "FDRlo_H", "FDRhi_H", "ORD_H", "SIG_H"]

DASH350 = ("-----------------;-----------------;-----------------; ;-----------------;"
           "-----------------;-----------------;-----------------; ;-----------------;"
           "-----------------;-----------------;-----------------;-----------------;"
           "-----------------; ;-----------------;-----------------;-----------------;"
           "-----------------;-----------------;-----------------; ;")
DASH56 = "-----------------;-----------------;-----------------; ;"


@dataclass
class ParsedStat:
    lines: list[str]
    header_idx: int        # index of the 'GFAG;GENES;...' line
    rows: list[list[str]]  # raw cells (unstripped) of each GFAG row
    footer: list[str]      # every line after the closing dash line of the table

    def row(self, name: str) -> list[str]:
        for r in self.rows:
            if r[0].strip() == name:
                return r
        raise KeyError(name)

    def cell(self, name: str, col: str) -> str:
        return self.row(name)[IDX[col]]

    def names(self) -> list[str]:
        return [r[0].strip() for r in self.rows]

    def footer_value(self, label: str) -> str:
        for line in self.footer:
            if line.startswith(label):
                return line.split(";", 1)[1]
        raise KeyError(label)

    def not_found(self) -> list[tuple[str, str]]:
        out, on = [], False
        for line in self.footer:
            if line == "GFAG(s);Gene(s) not found":
                on = True
                continue
            if on and ";" in line:
                g, gene = line.split(";", 1)
                out.append((g.strip(), gene.strip()))
        return out


def parse_stat(text: str) -> ParsedStat:
    lines = text.split("\n")
    if lines and lines[-1] == "":
        lines = lines[:-1]
    h = next(i for i, l in enumerate(lines) if l.startswith("GFAG;GENES;"))
    rows, j = [], h + 1
    while lines[j] != DASH350:
        rows.append(lines[j].split(";"))
        j += 1
    return ParsedStat(lines=lines, header_idx=h, rows=rows, footer=lines[j + 1:])


def read_text(path: Path) -> str:
    return Path(path).read_bytes().decode(LEGACY_ENCODING)


V2_ONLY_PREFIXES = ("Bootstrap seed:;", "SIG #: decided by the lower-tail")   # lines v1.0 never wrote


def without_seed_line(lines: list[str]) -> list[str]:
    """Drop the v2-only footer lines: the seed (Q2c) and the '#' glossary note (2026-11-28)."""
    return [l for l in lines if not l.startswith(V2_ONLY_PREFIXES)]


def masked(parsed: ParsedStat, cols=P_DEPENDENT) -> list[str]:
    """All lines with the given row cells blanked out (for byte comparison of the rest)."""
    out = list(parsed.lines)
    for k, r in enumerate(parsed.rows):
        cells = list(r)
        for c in cols:
            cells[IDX[c]] = "<masked>"
        out[parsed.header_idx + 1 + k] = ";".join(cells)
    return without_seed_line(out)


def fnum(cell: str) -> float:
    s = cell.strip()
    return math.nan if s in ("NaN", "NA") else float(s)


def write(path: Path, text: str) -> Path:
    path.write_text(text)
    return path


def make_inputs(tmp_path: Path, expr_lines: list[str], gfag_lines: list[str],
                header: str = "ID Gene ExpA CtrlB") -> tuple[Path, Path]:
    e = write(tmp_path / "expr.dat", header + "\n" + "\n".join(expr_lines) + "\n")
    g = write(tmp_path / "gfags.dat", "Group Gene\n" + "\n".join(gfag_lines) + "\n")
    return e, g


# --------------------------------------------------------------------------- statistics oracle
def legacy_h(values) -> float:
    """-sum p ln p / ln m over p > 0 (RULE-003); NaN-propagating like the legacy formula."""
    m = len(values)
    tot = sum(values)
    s = 0.0
    for v in values:
        p = v / tot if tot != 0 else math.nan
        if p > 0:
            s += p * math.log(p)
    return -s / math.log(m) if m > 1 else math.nan


def stat_n(sample) -> float:
    a = sum(x for x, _ in sample)
    b = sum(y for _, y in sample)
    return a / (a + b) if (a + b) != 0 else math.nan


def stat_h(sample) -> float:
    h1 = legacy_h([x for x, _ in sample])
    h2 = legacy_h([y for _, y in sample])
    d = h1 + h2
    return h1 / d if d != 0 else math.nan


def exact_exceed_prob(units, m: int, obs: float, stat, weights=None, eps: float = 1e-9, *,
                      conditional: bool = False, tail: str = "upper"):
    """Exact P(stat(sample) > obs) for m draws with replacement from `units`.

    Returns (strict, loose): strict counts bt > obs + eps, loose counts bt > obs - eps,
    so near-ties whose float outcome is implementation-dependent fall between them.
    NaN replicates never count (comparison with NaN is false).

    Defaults (unconditioned, upper tail) are the compat/legacy estimator count/nboot, where an
    undefined replicate stays in the denominator.
    conditional=True divides by P(stat defined): P(bt > obs | bt defined), the default-mode
    estimand since 2026-11-28 (p conditioned on defined draws, RULE-006).
    tail="lower" gives P(bt < obs) instead (strict bt < obs - eps, loose bt < obs + eps), the
    estimand of p_low behind '#' (RULE-006/RULE-008, 2026-11-28).
    """
    if tail not in ("upper", "lower"):
        raise ValueError(tail)
    n = len(units)
    w = weights or [1.0 / n] * n
    strict = loose = defined = 0.0
    for combo in itertools.product(range(n), repeat=m):
        pr = math.prod(w[i] for i in combo)
        bt = stat([units[i] for i in combo])
        if not math.isnan(bt):
            defined += pr
        if tail == "upper":
            strict += pr if bt > obs + eps else 0.0
            loose += pr if bt > obs - eps else 0.0
        else:
            strict += pr if bt < obs - eps else 0.0
            loose += pr if bt < obs + eps else 0.0
    if conditional:
        return strict / defined, loose / defined
    return strict, loose


def exact_defined_prob(units, m: int, stat, weights=None) -> float:
    """Exact P(stat(sample) is defined) for m draws with replacement from `units`
    (the expected fraction n_def / nboot, default mode, 2026-11-28)."""
    n = len(units)
    w = weights or [1.0 / n] * n
    return sum(math.prod(w[i] for i in combo)
               for combo in itertools.product(range(n), repeat=m)
               if not math.isnan(stat([units[i] for i in combo])))


def assert_count_close(count: int, n: int, q: float, *, k: float = 4.0, label: str = "") -> None:
    """Assert a Binomial(n, q) count (e.g. n_def of n bootstrap draws) is within k SE of n*q."""
    tol = k * math.sqrt(n * q * (1 - q)) + 1e-9
    assert abs(count - n * q) <= tol, f"{label}: count={count} not within {k} SE ({tol:.1f}) of {n * q:.1f}"


def nint_row_weights(n_rows: int) -> list[float]:
    """Legacy row probabilities of nint(r*(N-1)+1), r ~ U[0,1) (RULE-004)."""
    if n_rows == 1:
        return [1.0]
    w = [1.0 / (n_rows - 1)] * n_rows
    w[0] = w[-1] = 0.5 / (n_rows - 1)
    return w


def assert_p_close(p_obs: float, expected, nboot: int, *, k: float = 4.0, ref_runs: int | None = None,
                   ref_nboot: int | None = None, plus_one: bool = True, label: str = "") -> None:
    """Assert a bootstrap p-value is within k binomial standard errors of its expectation.

    `expected` is a probability q or a (strict, loose) interval of q. With plus_one the
    estimator is (count+1)/(nboot+1) (Q2e); otherwise count/nboot (legacy/compat).
    Default mode since 2026-11-28 (conditioned on defined draws): pass the row's n_def_* as
    `nboot` and a conditional q (exact_exceed_prob(..., conditional=True)).
    When the reference is itself a mean of `ref_runs` runs at `ref_nboot`, its variance is added.
    """
    lo_q, hi_q = (expected, expected) if isinstance(expected, (int, float)) else expected
    if plus_one:
        lo_e, hi_e = (nboot * lo_q + 1) / (nboot + 1), (nboot * hi_q + 1) / (nboot + 1)
    else:
        lo_e, hi_e = lo_q, hi_q
    q = min(max((lo_q + hi_q) / 2, 1.0 / nboot), 1 - 1.0 / nboot)
    var = q * (1 - q) / nboot
    if ref_runs:
        var += q * (1 - q) / ((ref_nboot or nboot) * ref_runs)
    tol = k * math.sqrt(var) + 1e-12
    assert lo_e - tol <= p_obs <= hi_e + tol, (
        f"{label}: p={p_obs:.5f} not within {k} SE ({tol:.5f}) of expected [{lo_e:.5f}, {hi_e:.5f}]"
    )
