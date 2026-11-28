"""Shared helpers for the landsub characterization suite.

Nothing here imports the code under test. The small reference readers (`ref_medusa`,
`ref_codes_column`, `ref_dedup`) are deliberately literal transcriptions of the legacy logic and
are used only to *derive expectations* (for example which oracle points the default mode must drop).
"""

from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pytest

LEGACY_ENCODING = "latin-1"
REL = 1e-6      # v1.0 computes in 32-bit REAL and points.dat is ES16.8E2
ABS = 1e-9      # for values that are exactly 0 in the legacy output
_SEP = re.compile(r"[\s,]+")


def fields(line: str) -> list[str]:
    s = line.strip(" \t\r\n,")
    return _SEP.split(s) if s else []


def read_text(path: Path) -> str:
    return Path(path).read_bytes().decode(LEGACY_ENCODING)


def write(path: Path, text: str) -> Path:
    Path(path).write_bytes(text.encode(LEGACY_ENCODING))
    return Path(path)


def medusa_text(edges, nodes, head: str = "*edges", sep_tag: str = "*nodes") -> str:
    """edges: [(a, b)], nodes: [(name, x, y)]."""
    s = head + "\n" + "".join(f"{a}\t{b}\n" for a, b in edges) + sep_tag + "\n"
    return s + "".join(f"{n}\t{x}\t{y}\n" for n, x, y in nodes)


def expr_text(rows, header: str = "ID Gene SampleA SampleB") -> str:
    """rows: [(probe, gene, s1[, s2[, ...]])]."""
    return header + "\n" + "".join("\t".join(str(v) for v in r) + "\n" for r in rows)


# --------------------------------------------------------------------------- oracle outputs
def parse_points_dat(text: str) -> tuple[str, list[tuple[float, float, float, float]]]:
    lines = text.splitlines()
    return lines[0], [tuple(float(v) for v in l.split()) for l in lines[1:] if l.strip()]


def parse_record_ids(text: str) -> list[str]:
    """The numbered IDs of a file_rec.log (v1.0 or new), in file order.

    A numbered line is `<int> <id>`; the numbers must run 1..n.
    """
    out = []
    for line in text.splitlines():
        m = re.fullmatch(r"\s*(\d+)\s+(\S.*?)\s*", line)
        if m:
            assert int(m.group(1)) == len(out) + 1, f"record log numbering broken at {line!r}"
            out.append(m.group(2))
    return out


def record_heading(text: str) -> str:
    """The '<x>(s) not found:' heading line, stripped."""
    for line in text.splitlines():
        if re.search(r"\(s\) not found:\s*$", line):
            return line.strip()
    raise AssertionError(f"no '(s) not found:' heading in record log:\n{text}")


def rows_of(lp) -> list[tuple[float, float, float, float]]:
    c = np.asarray(lp.coords, dtype=float).reshape(-1, 2)
    e = np.asarray(lp.exp, dtype=float)
    r = np.asarray(lp.ctr, dtype=float)
    return [(float(c[i, 0]), float(c[i, 1]), float(e[i]), float(r[i])) for i in range(len(e))]


def assert_points_match(got_rows, want_rows, *, label: str = "") -> None:
    """Same count, same order, every coordinate and signal within rel 1e-6."""
    assert len(got_rows) == len(want_rows), f"{label}: {len(got_rows)} points, oracle has {len(want_rows)}"
    for i, (g, w) in enumerate(zip(got_rows, want_rows)):
        assert g == pytest.approx(w, rel=REL, abs=ABS), f"{label}: point {i}: got {g}, oracle {w}"


# --------------------------------------------------------------------------- reference readers
def ref_medusa(path: Path) -> tuple[list[str], dict[str, tuple[float, float]], list[tuple[str, str]]]:
    """Literal Medusa reader for well-formed fixtures: (nodes in order, coords, raw edges)."""
    nodes, coords, edges = [], {}, []
    in_nodes = False
    for line in read_text(path).splitlines()[1:]:
        f = fields(line)
        if not f:
            continue
        if not in_nodes and f[0].lower() == "*nodes":
            in_nodes = True
        elif in_nodes:
            nodes.append(f[0])
            coords[f[0]] = (float(f[1]), float(f[2]))
        else:
            edges.append((f[0], f[1]))
    return nodes, coords, edges


def ref_dedup(edges: list[tuple[str, str]]) -> list[tuple[str, str]]:
    """landsub.f90:466-502 transcribed: keep edge i iff it occurs exactly once in edges[i:]
    (either orientation); a self-loop matches itself twice and is always dropped."""
    out = []
    for i, (a, b) in enumerate(edges):
        k = 0
        for c, d in edges[i:]:
            k += (a == c and b == d) + (a == d and b == c)
        if k == 1:
            out.append((a, b))
    return out


def ref_codes_column(path: Path, idmode_col: int) -> list[str]:
    """codes.ini rows in file order, the given 0-based column (the v1.0 positional join)."""
    lines = read_text(path).splitlines()[1:]
    return [l.split("\t")[idmode_col].strip() for l in lines if l.strip()]


def ref_expr_genes(path: Path) -> set[str]:
    return {fields(l)[1] for l in read_text(path).splitlines()[1:] if fields(l)}


def expected_default_from_oracle(oracle_rows, nodes, gene_ids, links, matched: set[str], build: str):
    """Oracle (compat) rows minus unmatched nodes and minus links touching one (Q2i).

    nodes/gene_ids: node names and their gene IDs in order; links: de-duplicated (a, b) node names.
    """
    gid = dict(zip(nodes, gene_ids))
    n = len(nodes) if build in ("node", "edgenode") else 0
    node_rows, link_rows = oracle_rows[:n], oracle_rows[n:]
    assert len(link_rows) == (len(links) if build != "node" else 0)
    keep = []
    if build in ("node", "edgenode"):
        keep += [r for name, r in zip(nodes, node_rows) if gid[name] in matched]
    if build in ("edge", "edgenode"):
        keep += [r for (a, b), r in zip(links, link_rows) if gid[a] in matched and gid[b] in matched]
    return keep
