"""Network files: Medusa, Pajek and plain edge-table readers, link de-duplication and validation.

Shared by `land` and `landtop`. Rules: RULE-010 (de-duplication), RULE-057/058 (format detection,
fixed so both commands read both formats with case-insensitive tags), RULE-059 (Medusa structure),
RULE-060 (Pajek structure, fixed to validate vertex indices and counts), RULE-061 (every edge
endpoint is a node; errors give the file line). Names are compared exactly and in full (v1.0 cut
them to 40 characters).

The edge table (new in v2) is the simplest format: one row per link with both endpoints'
coordinates, in the columns of TABLE_COLUMNS. The coordinates come from the user's own layout tool.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from viacomplex.io import _CONTROL, InputFormatError, parse_real, read_text
from viacomplex.io import short as _short

# Pajek names may be double-quoted and contain spaces; other fields split on blanks/commas.
_TOKEN = re.compile(r'"([^"]*)"|([^\s,"]+)')
_INT = re.compile(r"[+-]?\d+")
_BOM = "\ufeff"


class NetworkFormatError(ValueError):
    """A network file is malformed. `line` is the 1-based file line, or None."""

    def __init__(self, message: str, line: int | None = None) -> None:
        super().__init__(message if line is None else f"line {line}: {message}")
        self.line = line


@dataclass(frozen=True, eq=False)   # ndarray fields: identity equality, hashable
class Network:
    nodes: tuple[str, ...]
    coords: np.ndarray                       # (n, 2) float64
    links: tuple[tuple[int, int], ...]       # 0-based node indices, de-duplicated
    format: str                              # "medusa", "pajek" or "table"

    def __post_init__(self) -> None:
        self.coords.flags.writeable = False


def _tokens(line: str, n: int) -> list[str]:
    if line.count('"') % 2:
        raise NetworkFormatError("unterminated quote", n)
    # Quoted names are trimmed: the shipped stab_network.net has "ATR  " for ATR (Fortran ignores
    # trailing blanks when comparing).
    return [q.strip() if not u else u for q, u in _TOKEN.findall(line)] if line.strip() else []


def _lines(path: Path) -> list[tuple[int, list[str]]]:
    """(file line number, tokens) of every non-blank line. Gzip-compressed files are read too."""
    try:
        text = read_text(path)
    except InputFormatError as exc:
        raise NetworkFormatError(str(exc)) from None
    for bom in (_BOM, _BOM.encode("utf-8").decode("latin-1")):   # a byte-order mark, read either way
        text = text.removeprefix(bom)
    out = []
    for n, line in enumerate(text.splitlines(), start=1):
        toks = _tokens(line, n)
        if toks:
            out.append((n, toks))
    return out


def _coord(tok: str, line: int) -> float:
    try:
        return parse_real(tok)   # same number syntax as the expression file (Fortran D exponent too)
    except ValueError:
        raise NetworkFormatError(f"coordinate must be a finite number: {_short(tok)}", line) from None


def _int(tok: str) -> int:
    if not _INT.fullmatch(tok):
        raise ValueError(tok)
    return int(tok)


def read_network(path: str | Path) -> Network:
    """Read a Medusa (`*edges` … `*nodes` …), Pajek (`*Vertices N` … `*Edges` …) or edge-table
    (no tag: one link per row, see TABLE_COLUMNS) network."""
    lines = _lines(Path(path))
    if not lines:
        raise NetworkFormatError("network file is empty")
    tag = lines[0][1][0].lower()
    if tag == "*edges":
        return _medusa(lines)
    if tag == "*vertices":
        return _pajek(lines)
    if tag.startswith("*"):
        raise NetworkFormatError(
            f"unknown network format: first token is {_short(lines[0][1][0])}, expected *edges "
            f"(Medusa), *Vertices (Pajek) or an edge table", lines[0][0])
    return _table(lines)


# The edge table's columns. With a header row the columns are found by these names (any case, any
# order, other columns ignored); without one, the first six columns are taken in this order.
TABLE_COLUMNS = ("gene_a", "gene_b", "gene_a_x", "gene_a_y", "gene_b_x", "gene_b_y")


def _is_real(tok: str) -> bool:
    try:
        parse_real(tok)
    except ValueError:
        return False
    return True


def _table(lines) -> Network:
    """One link per row: gene_a gene_b gene_a_x gene_a_y gene_b_x gene_b_y. Lines starting with #
    are comments. A node's coordinates must be the same on every row it appears in."""
    rows = [(n, t) for n, t in lines if not t[0].startswith("#")]
    if not rows:
        raise NetworkFormatError("network has no edges")
    expected = " ".join(TABLE_COLUMNS)
    head_line, head = rows[0]
    if len(head) >= 6 and all(_is_real(tok) for tok in head[2:6]):
        cols = list(range(6))                                        # no header: positional
    else:
        names = [tok.lower() for tok in head]
        missing = [c for c in TABLE_COLUMNS if c not in names]
        if missing:
            raise NetworkFormatError(
                f"an edge table needs the columns {expected}: a header row naming them, or rows "
                f"of two node names and four numbers (missing: {', '.join(missing)})", head_line)
        repeated = sorted({c for c in TABLE_COLUMNS if names.count(c) > 1})
        if repeated:
            raise NetworkFormatError(f"column {repeated[0]} appears twice in the header", head_line)
        cols = [names.index(c) for c in TABLE_COLUMNS]
        rows = rows[1:]
    need = max(cols) + 1
    seen: dict[str, tuple[float, float, int]] = {}
    nodes, coords, edges = [], [], []
    for n, t in rows:
        if len(t) < need:
            raise NetworkFormatError(f"an edge row needs {need} columns ({expected}), found {len(t)}", n)
        a, b = t[cols[0]], t[cols[1]]
        for name, xi, yi in ((a, cols[2], cols[3]), (b, cols[4], cols[5])):
            xy = (_coord(t[xi], n), _coord(t[yi], n))
            if name not in seen:
                seen[name] = (*xy, n)
                nodes.append((n, name))
                coords.append(xy)
            elif seen[name][:2] != xy:
                x0, y0, n0 = seen[name]
                raise NetworkFormatError(
                    f"node {_short(name)} is at ({xy[0]:g}, {xy[1]:g}) here but at ({x0:g}, {y0:g}) "
                    f"on line {n0}; give each node one position", n)
        edges.append((n, a, b))
    if not edges:
        raise NetworkFormatError("network has no edges")
    if len(nodes) < 2:
        raise NetworkFormatError("network needs at least 2 nodes")
    return _build(nodes, coords, edges, "table")


def table_text(network: Network) -> str:
    """A network as an edge table with a header row (tab-separated), one row per link."""
    def name(i: int) -> str:   # names with blanks or commas are quoted, as the reader expects
        v = network.nodes[i]
        return f'"{v}"' if re.search(r"[\s,]", v) else v
    out = ["\t".join(TABLE_COLUMNS)]
    for i, j in network.links:
        (xa, ya), (xb, yb) = network.coords[i], network.coords[j]
        out.append("\t".join([name(i), name(j), repr(float(xa)), repr(float(ya)),
                              repr(float(xb)), repr(float(yb))]))
    return "\n".join(out) + "\n"


def _medusa(lines) -> Network:
    """RULE-059: edge lines until `*nodes`, then `name x y` node lines."""
    try:
        split = next(i for i, (_, t) in enumerate(lines) if t[0].lower() == "*nodes")
    except StopIteration:
        raise NetworkFormatError("Medusa file has no *nodes section") from None
    edges = []
    for n, t in lines[1:split]:
        if len(t) < 2:
            raise NetworkFormatError("an edge line needs two node names", n)
        edges.append((n, t[0], t[1]))
    names, coords = [], []
    for n, t in lines[split + 1:]:
        if len(t) < 3:
            raise NetworkFormatError("a node line needs a name and two coordinates", n)
        names.append((n, t[0]))
        coords.append((_coord(t[1], n), _coord(t[2], n)))
    if not edges:
        raise NetworkFormatError("network has no edges")
    if len(names) < 2:
        raise NetworkFormatError("network needs at least 2 nodes")
    return _build(names, coords, edges, "medusa")


def _pajek(lines) -> Network:
    """RULE-060: `*Vertices N`, N lines `idx name x y`, `*Edges`/`*Arcs`, `i j [w]` lines."""
    head_line, head = lines[0]
    try:
        count = _int(head[1])
    except (IndexError, ValueError):
        raise NetworkFormatError("*Vertices must be followed by the number of vertices", head_line) from None
    if count < 2:
        raise NetworkFormatError("network needs at least 2 nodes", head_line)
    try:
        split = next(i for i, (_, t) in enumerate(lines) if t[0].lower() in ("*edges", "*arcs"))
    except StopIteration:
        raise NetworkFormatError("Pajek file has no *Edges section") from None
    vertex_lines = lines[1:split]
    if len(vertex_lines) != count:
        where = lines[split][0] if len(vertex_lines) < count else vertex_lines[count][0]
        raise NetworkFormatError(
            f"*Vertices declares {count} vertices but {len(vertex_lines)} vertex lines follow", where)
    slots: list[tuple[int, str] | None] = [None] * count
    coords: list[tuple[float, float] | None] = [None] * count
    for n, t in vertex_lines:
        if len(t) < 4:
            raise NetworkFormatError("a vertex line needs an index, a name and two coordinates", n)
        try:
            idx = _int(t[0])
        except ValueError:
            raise NetworkFormatError(f"vertex index must be an integer: {_short(t[0])}", n) from None
        if not 1 <= idx <= count or slots[idx - 1] is not None:
            raise NetworkFormatError(f"vertex index {idx} is out of range or repeated", n)
        slots[idx - 1] = (n, t[1])
        coords[idx - 1] = (_coord(t[2], n), _coord(t[3], n))
    names = [s for s in slots if s is not None]
    edges = []
    for n, t in lines[split + 1:]:
        if len(t) < 2:
            raise NetworkFormatError("an edge line needs two vertex indices", n)
        try:
            i, j = _int(t[0]), _int(t[1])
        except ValueError:
            raise NetworkFormatError("edge endpoints must be vertex indices", n) from None
        for v in (i, j):
            if not 1 <= v <= count:
                raise NetworkFormatError(f"edge endpoint {v} is not a vertex (1..{count})", n)
        edges.append((n, names[i - 1][1], names[j - 1][1]))
    if not edges:
        raise NetworkFormatError("network has no edges")
    return _build(names, coords, edges, "pajek")


def _build(names, coords, edges, fmt) -> Network:
    index: dict[str, int] = {}
    for n, name in names:
        if _CONTROL.search(name):   # V2-004: names reach file_rec.log and the terminal
            raise NetworkFormatError(f"control characters are not allowed in a node name ({_short(name)})", n)
        if name in index:
            raise NetworkFormatError(f"node {_short(name)} is declared twice", n)
        index[name] = len(index)
    resolved = []
    for n, a, b in edges:   # RULE-061, reported at the edge's own file line
        for end in (a, b):
            if end not in index:
                raise NetworkFormatError(f"edge endpoint {_short(end)} is not a declared node", n)
        resolved.append((index[a], index[b]))
    return Network(tuple(name for _, name in names), np.array(coords, dtype=np.float64).reshape(-1, 2),
                   dedupe_links(resolved), fmt)


def dedupe_links(edges: list[tuple[int, int]]) -> tuple[tuple[int, int], ...]:
    """RULE-010: undirected; a repeated edge survives once, at the position and orientation of
    its last occurrence; self-loops are dropped."""
    last = {}
    for pos, (a, b) in enumerate(edges):
        last[frozenset((a, b))] = pos
    return tuple(edges[pos] for pos in sorted(last.values()) if edges[pos][0] != edges[pos][1])
