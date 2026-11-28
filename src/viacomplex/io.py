"""Readers for the expression matrix and GFAG lists, and the bundled GFAG list per ID namespace.

Rules: RULE-044, RULE-046 (list per idmode), RULE-047/RULE-034 ('/' is ordinary, Q5),
RULE-048 (empty files), RULE-049 (header labels), RULE-050 (four fields per data line),
RULE-051 (GFAG pairs), RULE-053 (the reader keeps duplicates; stats.analyze counts them once). IDs are never truncated (RULE-001, Q5).
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np

DATA_DIR = Path(__file__).resolve().parent / "data"

# RULE-044 / RULE-046 / Q2g: every ID namespace has its own bundled list (v1.0 sent the two
# Ensembl modes to the symbol list). Names are case-sensitive.
GFAG_FILES: dict[str, str] = {
    "symbol": "gfag_symbol.ini",
    "unigene": "gfag_unigene.ini",
    "uniprot": "gfag_uniprot.ini",
    "refseq": "gfag_refseq.ini",
    "entrez": "gfag_entrez.ini",
    "emblpeptide": "gfag_emblpep.ini",
    "emblgene": "gfag_emblgene.ini",
}
IDMODES = tuple(GFAG_FILES)

# Fields are separated by runs of blanks, tabs and commas, as in Fortran list-directed input.
_SEPARATORS = re.compile(r"[\s,]+")
# A finite real number. Fortran's D exponent is accepted, NaN and Infinity are not.
# The alternatives do not overlap, so matching is linear in the token length (V2-003: the old
# `\d+\.?\d*` backtracked quadratically on a long digit run with one bad character at the end).
_REAL = re.compile(r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eEdD][+-]?\d+)?")
# Control characters (C0, DEL, C1): never allowed in a name, so none reaches a terminal or a log (V2-004)
_CONTROL = re.compile(r"[\x00-\x1f\x7f-\x9f]")


class InputFormatError(ValueError):
    """An input file does not have the expected layout. `line` is the 1-based data line
    (the header excluded), or None when the problem is the file as a whole."""

    def __init__(self, message: str, line: int | None = None) -> None:
        super().__init__(message if line is None else f"line {line}: {message}")
        self.line = line


@dataclass(frozen=True)
class Expression:
    """Two-array expression matrix: one row per probe."""

    labels: tuple[str, str]   # array 1 (experiment) and array 2 (control) names, RULE-049
    probe_ids: list[str]
    gene_ids: list[str]
    signals: np.ndarray       # shape (n_probes, samples), float64


def _fields(line: str) -> list[str]:
    line = line.strip(" \t\r\n,")
    return _SEPARATORS.split(line) if line else []


def _data_lines(path: Path, what: str) -> tuple[list[str], list[str]]:
    """Return (header fields, data lines). Trailing blank lines are dropped."""
    text = Path(path).read_text(encoding="latin-1")
    lines = text.splitlines()
    while lines and not lines[-1].strip():
        lines.pop()
    if not lines:
        raise InputFormatError(f"{what} file is empty")   # RULE-048; v1.0 crashed (SEC-014)
    return _fields(lines[0]), lines[1:]


def parse_real(token: str) -> float:
    """A finite real in Fortran list-directed syntax (D exponent accepted; NaN, Infinity and
    Python-only forms such as `1_000` rejected). Raises ValueError."""
    if not _REAL.fullmatch(token):
        raise ValueError(token)
    value = float(token.replace("d", "e").replace("D", "e"))
    if not math.isfinite(value):   # e.g. 1e999 overflows to inf
        raise ValueError(token)
    return value


def short(token: str, width: int = 60) -> str:
    """A token as quoted in an error message, cut to `width` characters (V2-010)."""
    return repr(token) if len(token) <= width else repr(token[:width]) + f"... ({len(token)} characters)"


def check_name(token: str, line: int, what: str) -> None:
    """A name from an input file that is written into a report, a log or the terminal.
    - ';' is stat.csv's column separator: it would shift the report's columns (SEC-012).
    - '"' is the spreadsheet text quote: `"=..."` would reach the spreadsheet as a formula (V2-001).
    - Control characters could drive the terminal or forge log lines (V2-004).
    Header problems are reported as line 0. Applies in compat_v1 mode too."""
    where = line if line else None
    if ";" in token:
        raise InputFormatError(f"';' is not allowed in a {what} ({short(token)}): it is the report's "
                               f"column separator", where)
    if '"' in token:
        raise InputFormatError(f"'\"' is not allowed in a {what} ({short(token)}): spreadsheets read it "
                               f"as a text quote", where)
    if _CONTROL.search(token):
        raise InputFormatError(f"control characters are not allowed in a {what} ({short(token)})", where)


_no_separator = check_name   # the name used before V2-001


def read_expression(path: str | Path, *, samples: int = 2, nonnegative: bool = False) -> Expression:
    """Read `header` then `probe gene signal_1 [signal_2] [ignored...]` lines (RULE-049/050).
    `samples` is the number of signal columns read: 2 for stat and two-sample land, 1 for
    one-sample land, where any further column is ignored (RULE-054). `nonnegative` rejects
    negative signals with their line number (the commands' default mode)."""
    if samples not in (1, 2):
        raise ValueError("samples must be 1 or 2")
    header, body = _data_lines(Path(path), "expression")
    labels = (header[2] if len(header) > 2 else "", header[3] if len(header) > 3 else "")
    for label in labels:
        check_name(label, 0, "array label")
    probes: list[str] = []
    genes: list[str] = []
    values: list[tuple[float, ...]] = []
    want = 2 + samples
    for n, line in enumerate(body, start=1):
        f = _fields(line)
        if not f:
            raise InputFormatError("blank line in the expression data", n)
        if len(f) < want:
            expected = "two signal values" if samples == 2 else "a signal value"
            raise InputFormatError(
                f"expected probe, gene and {expected}, found {len(f)} field(s)", n)
        try:
            row = tuple(parse_real(v) for v in f[2:want])
        except ValueError:
            raise InputFormatError(f"signal values must be numbers: {short(' '.join(f[2:want]))}", n) from None
        if nonnegative and any(v < 0 for v in row):
            raise InputFormatError("signals must be non-negative (intensities, not log ratios)", n)
        values.append(row)
        check_name(f[0], n, "probe ID")
        check_name(f[1], n, "gene ID")
        probes.append(f[0])
        genes.append(f[1])
    if not values:
        raise InputFormatError("expression file has a header but no data lines")   # RULE-048
    return Expression(labels, probes, genes, np.array(values, dtype=np.float64).reshape(-1, samples))


def read_gfags(path: str | Path) -> list[tuple[str, str]]:
    """Read `header` then `group gene [ignored...]` lines (RULE-051). Blank lines are skipped,
    duplicates kept here (RULE-053; analyze() counts them once in default mode)."""
    _, body = _data_lines(Path(path), "GFAG list")
    rows: list[tuple[str, str]] = []
    for n, line in enumerate(body, start=1):
        f = _fields(line)
        if not f:
            continue
        if len(f) < 2:
            raise InputFormatError(f"expected a group name and a gene ID, found {short(f[0])} only", n)
        check_name(f[0], n, "group name")
        check_name(f[1], n, "gene ID")
        rows.append((f[0], f[1]))
    if not rows:
        raise InputFormatError("GFAG list has a header but no data lines")   # RULE-048
    return rows


def gfag_file_for(idmode: str) -> Path:
    """The bundled GFAG list for an ID namespace (RULE-046, Q2g). Unknown modes are an error."""
    try:
        return DATA_DIR / GFAG_FILES[idmode]
    except KeyError:
        raise ValueError(
            f"unknown idmode {idmode!r}; expected one of: {', '.join(IDMODES)}") from None
