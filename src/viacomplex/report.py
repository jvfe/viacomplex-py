"""Write a StatResult as the semicolon-separated `stat.csv` report (RULE-072, RULE-073).

The layout, column widths and number formats are v1.0's (statsub.f90 FORMAT statements),
so existing spreadsheets keep working. Default-mode differences: undefined cells print `NA`
instead of `NaN`, long names are not cut to 40 characters, and a `Bootstrap seed:` line
records how to reproduce the p-values (Q2c; compat_v1 output omits it). The file is ISO-8859-1 with LF line endings,
like the original (its glossary contains the byte 0xB4).
"""

from __future__ import annotations

import math
from pathlib import Path

from viacomplex._cli import atomic_write
from viacomplex.stats import LEGACY_ID_WIDTH, GfagRow, StatResult

ENCODING = "latin-1"
FORMULA_LEADS = ("=", "+", "-", "@", "|", "\t", "\r")   # OWASP CSV injection: cells starting with these

TITLE_V1 = "ViaComplex V.1.0 (Beta): statistical analysis of GFAGs"   # compat_v1 (byte-equivalence)
TITLE = "ViaComplex V.2.0: statistical analysis of GFAGs"            # default: says which program wrote it
_CELL = "-" * 17
DASH_TABLE = ";".join([_CELL] * 3 + [" "] + [_CELL] * 4 + [" "] + [_CELL] * 6 + [" "]
                      + [_CELL] * 6 + [" "]) + ";"
DASH_SHORT = ";".join([_CELL] * 3 + [" "]) + ";"
GROUP_HEADER = ("GFAG atributes;;;;GFAG activity;;GFAG diversity;;;GFAG comparison: activity;;;;;;;"
                "GFAG comparison: diversity")
GLOSSARY = [
    "M_Alpha: Number of GFAG elements for bootstrapping",
    "N_Alpha1: GFAG\xb4s activity level in Array-1",
    "N_Alpha2: GFAG\xb4s activity level in Array-2",
    "H_Alpha1: GFAG\xb4s diversity in Array-1",
    "H_Alpha2: GFAG\xb4s diversity in Array-2",
    "N_Alpha: GFAG relative activity [N_Alpha1/ (N_Alpha1+ N_Alpha2)]",
    "H_Alpha: GFAG relative diversity [H_Alpha1/ (H_Alpha1+ H_Alpha2)]",
    "FDR: False Discovery Rate",
    "ORD: P-Value ordering",
    "SIG: *(significant increase), #(significant dencrease), NS(non-significant for the FDR)",
]
_WARNING_RULE = " " + "-" * 52
NOT_FOUND_HEADER = [" ", " ", _WARNING_RULE, " WARNING!!!", " There are genes not found in the arrays...",
                    " It may bias the results.", _WARNING_RULE, "GFAG(s);Gene(s) not found"]


def write_stat_csv(result: StatResult, path: str | Path, *, labels: tuple[str, str],
                   fdrcut: float, signals: str = "") -> None:
    """Write the report, replacing any existing file (RULE-067). The file is written to a
    temporary name in the same directory and renamed into place, so a failed write never
    leaves a truncated report or destroys the previous one."""
    lines = render_stat_csv(result, labels=labels, fdrcut=fdrcut, signals=signals)
    data = ("\n".join(lines) + "\n").encode(ENCODING)
    atomic_write(path, lambda tmp: Path(tmp).write_bytes(data))



def render_stat_csv(result: StatResult, *, labels: tuple[str, str], fdrcut: float,
                    signals: str = "") -> list[str]:
    """`signals` describes how the signals were prepared (log2 input, min signal, pseudocount);
    the report records it on a 'Signals:' line when there is any."""
    fmt = _Formatter(result.compat_v1)
    lo, hi = f"FDR:{fdrcut:5.3f}", f"FDR:{1 - fdrcut:5.3f}"
    lines = [
        TITLE_V1 if result.compat_v1 else TITLE,
        "Array_1 (Exp.):;" + fmt.text(labels[0]),
        "Array_2 (Contr.):;" + fmt.text(labels[1]),
        DASH_TABLE, GROUP_HEADER, DASH_TABLE,
        ("GFAG;GENES;M_Alpha; ;N_Alpha1;N_Alpha2;H_Alpha1;H_Alpha2; ;N_Alpha;P-Value;"
         f"{lo};{hi};ORD;SIG; ;H_Alpha;P-Value;{lo};{hi};ORD;SIG"),
    ]
    lines += [fmt.row(r) for r in result.rows]
    lines += [
        DASH_TABLE,
        f"No. of probes in the GeneShips:;{result.n_probes:7d}",
        f"No. of genes in all GFAGs:;{result.n_gfag_rows:7d}",
        f"No. of matched gene/probe pairs:;{result.n_matched:7d}",
    ]
    if not result.compat_v1:   # Q2c; v1 had no seed, and compat output keeps v1's exact layout
        lines.append(f"Bootstrap seed:;{result.seed}")
        if signals:
            lines.append(f"Signals:;{signals}")
    lines += [DASH_SHORT, *GLOSSARY]
    if not result.compat_v1:   # '#' is decided by a lower-tail p that has no column (2026-11-28)
        lines.append("SIG #: decided by the lower-tail bootstrap p-value (draws below the observed "
                     "value), which is not shown; P-Value is the upper-tail p behind *")
    if result.not_found:   # RULE-073
        lines += NOT_FOUND_HEADER
        lines += [fmt.text(g) + ";" + fmt.text(gene) for g, gene in result.not_found]
        lines.append(_WARNING_RULE)
    return lines


class _Formatter:
    """Fortran edit descriptors as v1.0 printed them (ifort rounds exact ties to even, which
    Python's %f also does)."""

    def __init__(self, compat_v1: bool) -> None:
        self.compat_v1 = compat_v1
        self.undefined = "NaN" if compat_v1 else "NA"

    def text(self, s: str) -> str:
        """A40: padded to 40; v1 also cut longer text to 40. Default mode (SEC-012, 2026-11-28): a
        cell that a spreadsheet would treat as a formula (leading = + - @ tab CR) gets a leading '
        so it is shown as text; compat_v1 keeps v1.0's bytes."""
        if self.compat_v1:
            return s[:LEGACY_ID_WIDTH].ljust(LEGACY_ID_WIDTH)
        if s[:1] in FORMULA_LEADS and s:
            s = "'" + s
        return s.ljust(LEGACY_ID_WIDTH)

    def real(self, x: float, width: int = 10, decimals: int = 4) -> str:
        """Fw.d. Negative zero prints unsigned, as ifort does."""
        if math.isnan(x):
            s = self.undefined
        elif math.isinf(x):
            s = "Infinity" if x > 0 else "-Infinity"
        else:
            s = f"{x + 0.0:.{decimals}f}"   # + 0.0 turns -0.0 into 0.0
        return s.rjust(width) if len(s) <= width else "*" * width

    def flag(self, sig: str) -> str:   # A3
        return sig.ljust(3)

    def row(self, r: GfagRow) -> str:
        f = self.real
        cells = [
            self.text(r.name), f(r.genes, decimals=1), f(r.m_alpha, decimals=1), " ",
            f(r.n_alpha1, decimals=2), f(r.n_alpha2, decimals=2), f(r.h_alpha1), f(r.h_alpha2), " ",
            f(r.n_alpha), f(r.p_n), f(r.fdr_n_low), f(r.fdr_n_high), f(r.ord_n, decimals=3),
            self.flag(r.sig_n), " ",
            f(r.h_alpha), f(r.p_h), f(r.fdr_h_low), f(r.fdr_h_high), f(r.ord_h, decimals=3),
            self.flag(r.sig_h),
        ]
        return ";".join(cells)
