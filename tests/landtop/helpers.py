"""Shared helpers for the landtop characterization suite.

Nothing here imports `viacomplex.topology` or `viacomplex.landtop_cli` (the code under test).
`ref_overlap` and `ref_dedup` are deliberately literal, slow transcriptions of the legacy loops
(landtop.f90:206-242 and 278-380); they only derive expectations.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

LEGACY_ENCODING = "latin-1"
REL = 1e-6      # v1.0 computes in 32-bit REAL and points.dat is ES16.8E2
ABS = 1e-12


def write(path: Path, text: str) -> Path:
    Path(path).write_bytes(text.encode(LEGACY_ENCODING))
    return Path(path)


def medusa_text(edges, nodes, head: str = "*edges", sep_tag: str = "*nodes") -> str:
    """edges: [(a, b)], nodes: [(name, x, y)]."""
    s = head + "\n" + "".join(f"{a}\t{b}\n" for a, b in edges) + sep_tag + "\n"
    return s + "".join(f"{n}\t{x}\t{y}\n" for n, x, y in nodes)


def pajek_text(nodes, edges, head: str = "*Vertices", sep_tag: str = "*Edges", weights=False) -> str:
    """nodes: [(name, x, y)] (index = position, 1-based); edges: [(i, j)] 1-based."""
    s = f"{head} {len(nodes)}\n" + "".join(f'{i}\t"{n}"\t{x}\t{y}\n' for i, (n, x, y) in enumerate(nodes, 1))
    s += sep_tag + "\n"
    return s + "".join(f"{i}\t{j}" + ("\t1" if weights else "") + "\n" for i, j in edges)


def make_network(tmp_path: Path, edges, nodes, name: str = "net.dat", **kw):
    """Write a Medusa file and read it with the shared reader (viacomplex.network)."""
    from viacomplex.network import read_network
    return read_network(write(Path(tmp_path) / name, medusa_text(edges, nodes, **kw)))


def direct_network(n: int, links, coords=None):
    """A Network built directly (links already de-duplicated, 0-based), for property tests."""
    from viacomplex.network import Network
    c = np.zeros((n, 2)) if coords is None else np.asarray(coords, dtype=np.float64).reshape(n, 2)
    return Network(tuple(f"N{i}" for i in range(n)), c.copy(), tuple((int(a), int(b)) for a, b in links), "medusa")


# --------------------------------------------------------------------------- oracle outputs
def parse_points_dat(text: str) -> tuple[str, list[tuple[float, float, float]]]:
    lines = text.splitlines()
    return lines[0], [tuple(float(v) for v in l.split()) for l in lines[1:] if l.strip()]


def header_count(header: str) -> int:
    assert header.startswith("# landdata_top n="), header
    return int(header.split("=")[1])


def last_message(run) -> str:
    """What the single command printed: console text after the first `ViaComplex >` prompt."""
    parts = run.console.split("ViaComplex > ", 1)
    return parts[1] if len(parts) == 2 else run.console


def rows_of(op) -> list[tuple[float, float, float]]:
    c = np.asarray(op.coords, dtype=float).reshape(-1, 2)
    v = np.asarray(op.value, dtype=float)
    return [(float(c[i, 0]), float(c[i, 1]), float(v[i])) for i in range(len(v))]


def assert_points_match(got_rows, want_rows, *, label: str = "") -> None:
    """Same count, same order, every coordinate and TO within rel 1e-6."""
    assert len(got_rows) == len(want_rows), f"{label}: {len(got_rows)} points, oracle has {len(want_rows)}"
    for i, (g, w) in enumerate(zip(got_rows, want_rows)):
        assert g == pytest.approx(w, rel=REL, abs=ABS), f"{label}: point {i}: got {g}, oracle {w}"


# --------------------------------------------------------------------------- reference transcriptions
def ref_dedup(edges):
    """landtop.f90:206-242: keep edge i iff it occurs exactly once in edges[i:] (either
    orientation); a self-loop matches itself twice and is always dropped."""
    out = []
    for i, (a, b) in enumerate(edges):
        k = sum((a == c and b == d) + (a == d and b == c) for c, d in edges[i:])
        if k == 1:
            out.append((a, b))
    return out


def ref_degrees(n: int, links) -> list[int]:
    """landtop.f90:278-284: conec(i) = number of link endpoints equal to i."""
    return [sum((a == i) + (b == i) for a, b in links) for i in range(n)]


def ref_overlap(n: int, links) -> tuple[list[tuple[int, int]], list[float]]:
    """landtop.f90:297-391 transcribed: every ordered (i, j), i != j, row-major, TO > 0 kept.
    TO = (shared + teta) / (min(k_i, k_j) + 1 - teta); teta counts the links joining i and j."""
    nb = [[] for _ in range(n)]
    for a, b in links:
        nb[a].append(b)
        nb[b].append(a)
    pairs, vals = [], []
    for i in range(n):
        for j in range(n):
            if i == j:
                continue
            conta = sum(1 for p in nb[i] for q in nb[j] if p == q)
            kt = min(len(nb[i]), len(nb[j]))
            teta = sum(1 for a, b in links if (a, b) in ((i, j), (j, i)))
            to = (conta + teta) / (kt + 1 - teta)
            if to > 0:
                pairs.append((i, j))
                vals.append(to)
    return pairs, vals


def random_links(rng: np.random.Generator, n: int, p: float) -> list[tuple[int, int]]:
    """Unique undirected links (random orientation), in random order."""
    links = [(i, j) if rng.random() < 0.5 else (j, i)
             for i in range(n) for j in range(i + 1, n) if rng.random() < p]
    order = rng.permutation(len(links))
    return [links[k] for k in order]
