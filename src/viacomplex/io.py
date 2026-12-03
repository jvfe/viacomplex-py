"""Readers for the expression matrix and GFAG lists, and the bundled GFAG list per ID namespace.

Rules: RULE-044, RULE-046 (list per idmode), RULE-047/RULE-034 ('/' is ordinary, Q5),
RULE-048 (empty files), RULE-049 (header labels), RULE-050 (four fields per data line),
RULE-051 (GFAG pairs), RULE-053 (the reader keeps duplicates; stats.analyze counts them once). IDs are never truncated (RULE-001, Q5).

New in v2 (none of it changes a v1.0 file read with the defaults): signal columns chosen by header
name with replicates averaged (`Columns`), log2 input (`log2=True`), and an optional minimum-signal
filter and pseudocount (`adjust_signals`), gzip-compressed files (`read_text`), GMT gene-set files
(`read_gmt`), and Ensembl version suffixes (`strip_ensembl_versions`).
"""

from __future__ import annotations

import gzip
import math
import re
import zlib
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
    extra_columns: tuple[str, ...] = ()   # v1.0 layout: header fields after the fourth (not read)


V1_LAYOUT = ("probe", "gene", "experiment", "control")
LOG2_MAX = 64.0   # a log2 value above this (2^64) cannot be an expression level


@dataclass(frozen=True)
class Columns:
    """Signal columns chosen by header name (new in v2), instead of v1.0's fixed layout
    `probe gene experiment control`. Several columns per condition are replicates: each row's
    signal is their mean. `gene` defaults to the first column; there is no probe column."""

    exp: tuple[str, ...]
    ctr: tuple[str, ...] = ()
    gene: str | None = None


def _fields(line: str) -> list[str]:
    line = line.strip(" \t\r\n,")
    return _SEPARATORS.split(line) if line else []


GZIP_LIMIT = 2 * 1024 ** 3   # a compressed input may expand to at most 2 GiB


def read_text(path: str | Path) -> str:
    """An input file's text (Latin-1, as v1.0 read it). A gzip-compressed file (recognised by its
    first bytes, whatever its name) is decompressed, up to GZIP_LIMIT so a small file cannot expand
    to fill the memory."""
    with open(path, "rb") as fh:
        head = fh.read(2)
        fh.seek(0)
        if head != b"\x1f\x8b":
            return fh.read().decode("latin-1")
        try:
            with gzip.GzipFile(fileobj=fh) as gz:
                data = gz.read(GZIP_LIMIT + 1)
        except (OSError, EOFError, zlib.error) as exc:
            raise InputFormatError(f"cannot decompress this gzip file ({exc})") from None
    if len(data) > GZIP_LIMIT:
        raise InputFormatError(f"the gzip file expands to more than {GZIP_LIMIT // 1024 ** 3} GiB")
    return data.decode("latin-1")


def _data_lines(path: Path, what: str) -> tuple[list[str], list[str]]:
    """Return (header fields, data lines). Trailing blank lines are dropped."""
    text = read_text(path)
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


def read_expression(path: str | Path, *, samples: int = 2, nonnegative: bool = False,
                    columns: Columns | None = None, log2: bool = False) -> Expression:
    """Read `header` then `probe gene signal_1 [signal_2] [ignored...]` lines (RULE-049/050).
    `samples` is the number of signal columns read: 2 for stat and two-sample land, 1 for
    one-sample land, where any further column is ignored (RULE-054). `nonnegative` rejects
    negative signals with their line number (the commands' default mode).

    `columns` (new in v2) reads the columns named in the header instead, averaging replicates;
    `log2` converts log2 values to amounts (2**x) before any averaging."""
    if samples not in (1, 2):
        raise ValueError("samples must be 1 or 2")
    header, body = _data_lines(Path(path), "expression")
    if columns is not None:
        return _read_named(header, body, samples, columns, nonnegative, log2)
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
                f"expected probe, gene and {expected}, found {len(f)} field(s) (to choose columns "
                f"by name, use --exp and --ctr)", n)
        try:
            row = tuple(parse_real(v) for v in f[2:want])
        except ValueError:
            raise InputFormatError(f"signal values must be numbers: {short(' '.join(f[2:want]))}", n) from None
        if log2:
            row = tuple(_unlog2(v, n) for v in row)
        if nonnegative and any(v < 0 for v in row):
            raise InputFormatError(_NEGATIVE, n)
        values.append(row)
        check_name(f[0], n, "probe ID")
        check_name(f[1], n, "gene ID")
        probes.append(f[0])
        genes.append(f[1])
    if not values:
        raise InputFormatError("expression file has a header but no data lines")   # RULE-048
    return Expression(labels, probes, genes, np.array(values, dtype=np.float64).reshape(-1, samples),
                      tuple(header[len(V1_LAYOUT):]))


_NEGATIVE = ("signals must be non-negative (intensities or normalised counts, not log values; for "
             "log2 values use --log2)")


def _unlog2(value: float, line: int) -> float:
    if value > LOG2_MAX:
        raise InputFormatError(f"--log2: {value:g} cannot be a log2 value (2^{value:g}); are the "
                               f"signals already linear?", line)
    return 2.0 ** value


def _unquote(token: str) -> str:
    """R's write.csv and spreadsheets quote text: "TP53" is TP53 (named-column files only)."""
    return token[1:-1] if len(token) >= 2 and token[0] == token[-1] == '"' else token


def _read_named(header: list[str], body: list[str], samples: int, columns: Columns,
                nonnegative: bool, log2: bool) -> Expression:
    header = [_unquote(h) for h in header]
    first = next((_fields(line) for line in body if line.strip()), [])
    if len(first) == len(header) + 1:   # R write.table / pandas: no name above the row-name column
        header = [""] + header

    def index(name: str, option: str) -> int:
        hits = [i for i, h in enumerate(header) if h == name]
        if not hits:
            shown = ", ".join(h for h in header[:12] if h) + (", ..." if len(header) > 12 else "")
            raise InputFormatError(f"{option}: no column named {short(name)} in the header "
                                   f"(columns: {shown})")
        if len(hits) > 1:
            raise InputFormatError(f"{option}: {len(hits)} columns are named {short(name)}")
        return hits[0]

    if not columns.exp:
        raise ValueError("Columns needs at least one experiment column")
    if samples == 2 and not columns.ctr:
        raise ValueError("two-sample input needs at least one control column")
    gene = 0 if columns.gene is None else index(columns.gene, "--gene-col")
    exp = [index(c, "--exp") for c in columns.exp]
    ctr = [index(c, "--ctr") for c in columns.ctr] if samples == 2 else []
    for option, chosen in (("--exp", exp), ("--ctr", ctr)):
        if len(set(chosen)) < len(chosen):
            raise InputFormatError(f"{option} names a column twice")
        if gene in chosen:
            raise InputFormatError(f"{option}: column {short(header[gene])} is the gene column")
    both = sorted(set(exp) & set(ctr))
    if both:
        raise InputFormatError(f"column {short(header[both[0]])} is in both --exp and --ctr")
    labels = ("+".join(columns.exp), "+".join(columns.ctr) if samples == 2 else "")
    for label in labels:
        check_name(label, 0, "array label")

    genes: list[str] = []
    values: list[tuple[float, ...]] = []
    for n, line in enumerate(body, start=1):
        f = [_unquote(x) for x in _fields(line)]
        if not f:
            raise InputFormatError("blank line in the expression data", n)
        if len(f) != len(header):
            raise InputFormatError(f"expected {len(header)} fields as in the header, found {len(f)} "
                                   f"(empty values are not allowed)", n)
        groups = [exp] + ([ctr] if samples == 2 else [])
        row = []
        for idx in groups:
            try:
                vals = [parse_real(f[i]) for i in idx]
            except ValueError:
                raise InputFormatError(f"signal values must be numbers: "
                                       f"{short(' '.join(f[i] for i in idx))}", n) from None
            if log2:
                vals = [_unlog2(v, n) for v in vals]
            if nonnegative and any(v < 0 for v in vals):
                raise InputFormatError(_NEGATIVE, n)
            row.append(math.fsum(vals) / len(vals))
        if not f[gene]:
            raise InputFormatError("empty gene ID", n)
        check_name(f[gene], n, "gene ID")
        genes.append(f[gene])
        values.append(tuple(row))
    if not values:
        raise InputFormatError("expression file has a header but no data lines")   # RULE-048
    return Expression(labels, list(genes), genes, np.array(values, dtype=np.float64).reshape(-1, samples))


def looks_log_scaled(expr: Expression) -> bool:
    """True for genome-scale data whose signals are all small and not whole numbers: what log2
    intensities (RMA), log-CPM or VST values look like. Amounts are never all below 32 there."""
    s = expr.signals
    return s.shape[0] >= 50 and float(s.max()) <= 32.0 and bool(np.any(s != np.round(s)))


def adjust_signals(expr: Expression, *, min_signal: float | None = None,
                   pseudocount: float = 0.0) -> tuple[Expression, int]:
    """Optional low-signal handling (new in v2, off by default): rows whose signals are all below
    `min_signal` are left out (as if not measured), then `pseudocount` is added to every signal.
    Returns the adjusted matrix and the number of rows left out."""
    s = expr.signals
    keep = np.ones(len(s), dtype=bool) if min_signal is None else (s >= min_signal).any(axis=1)
    if not keep.any():
        raise InputFormatError(f"every row has all its signals below --min-signal {min_signal:g}")
    kept = np.flatnonzero(keep)
    adjusted = Expression(expr.labels, [expr.probe_ids[i] for i in kept],
                          [expr.gene_ids[i] for i in kept], s[keep] + pseudocount, expr.extra_columns)
    return adjusted, int(len(s) - len(kept))


def is_gmt(path: str | Path) -> bool:
    name = Path(path).name.lower()
    return name.endswith(".gmt") or name.endswith(".gmt.gz")


def read_gmt(path: str | Path) -> list[tuple[str, str]]:
    """A GMT gene-set file (MSigDB, Enrichr; new in v2): no header, one set per line,
    `name<TAB>description<TAB>gene<TAB>gene...`. Returns (set, gene) rows like read_gfags."""
    rows: list[tuple[str, str]] = []
    for n, line in enumerate(read_text(path).split("\n"), start=1):   # a stray \r is not a line break
        if not line.strip():
            continue
        f = line.rstrip("\r").split("\t")
        if len(f) < 2:
            raise InputFormatError("expected a GMT line: set name, description and genes, separated "
                                   "by tabs", n)
        name = f[0].strip()
        if not name:
            raise InputFormatError("empty gene-set name", n)
        check_name(name, n, "group name")
        for gene in (g.strip() for g in f[2:]):
            if gene:
                check_name(gene, n, "gene ID")
                rows.append((name, gene))
    if not rows:
        raise InputFormatError("the GMT file has no genes")
    return rows


_ENSEMBL_VERSIONED = re.compile(r"(ENS[A-Z]*[EGPRT]\d{11})\.\d+")


def strip_ensembl_versions(ids: list[str]) -> tuple[list[str], int]:
    """ENSG00000141510.17 -> ENSG00000141510 (any Ensembl species prefix; other IDs are kept as
    they are). Returns the IDs and how many changed."""
    out, changed = [], 0
    for i in ids:
        m = _ENSEMBL_VERSIONED.fullmatch(i)
        if m:
            out.append(m.group(1))
            changed += 1
        else:
            out.append(i)
    return out, changed


def read_gfags(path: str | Path) -> list[tuple[str, str]]:
    """Read `header` then `group gene [ignored...]` lines (RULE-051). Blank lines are skipped,
    duplicates kept here (RULE-053; analyze() counts them once in default mode). A `.gmt` file is
    read as GMT (read_gmt)."""
    if is_gmt(path):
        return read_gmt(path)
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
