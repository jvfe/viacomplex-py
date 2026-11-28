"""Expression landscape point sets for a gene network (the `land` command's data stage).

Rules: RULE-009 (node signal = mean of the node gene's probes; Q2i: unmatched nodes and their links
are left out), RULE-011 (link point = midpoint, signals = endpoint means), RULE-012 (build mode),
RULE-054 (one-sample mode, control = 1), RULE-055 (built-in model vs user network), RULE-056 (Q2j:
built-in model joined by ID, validated), RULE-068 (record log of missing nodes).
"""

from __future__ import annotations

import csv
import os
import stat
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from viacomplex.io import IDMODES as _IO_IDMODES
from viacomplex.io import Expression
from viacomplex.network import Network, read_network

DATA_DIR = Path(__file__).resolve().parent / "data"

# codes.ini header column of each ID namespace; the first column is ORD_NETWORK.
IDMODE_HEADERS: dict[str, str] = {
    "symbol": "Gene_Symbol", "entrez": "Entrez_Gene_ID", "refseq": "RefSeq",
    "uniprot": "UniProt_ID", "emblgene": "Ensembl_Gene_ID", "emblpeptide": "Ensembl_Peptide_ID",
    "unigene": "UniGene_ID",   # the shipped header adds the build: UniGene_ID_(Build_216)
}
IDMODES = _IO_IDMODES   # one list of namespaces for every command (io is the source of truth)
assert set(IDMODE_HEADERS) == set(IDMODES)
BUILDS = ("node", "edge", "edgenode")


class ModelError(ValueError):
    """The network and its gene ID table do not describe the same nodes."""


@dataclass(frozen=True, eq=False)   # ndarray fields: identity equality, hashable
class LandscapePoints:
    coords: np.ndarray            # (k, 2)
    exp: np.ndarray               # (k,)
    ctr: np.ndarray               # (k,)
    kind: tuple[str, ...]         # "node" or "link" per point
    not_found: tuple[str, ...]    # gene IDs of nodes with no probe, in node order
    # May be empty (e.g. no node matched): consumers must check len() before gridding.

    def __post_init__(self) -> None:
        for a in (self.coords, self.exp, self.ctr):
            a.flags.writeable = False

    @property
    def n_nodes(self) -> int:
        """Node points come first, then link points (RULE-012)."""
        return self.kind.count("node")

    def __len__(self) -> int:
        return len(self.kind)


# --------------------------------------------------------------------------- built-in model
def load_builtin_model(idmode: str) -> tuple[Network, tuple[str, ...]]:
    """The bundled genome-maintenance network and each node's gene ID in `idmode` (RULE-055)."""
    return load_model(DATA_DIR / "netmod.ini", DATA_DIR / "codes.ini", idmode)


def load_builtin_network() -> Network:
    """The bundled genome-maintenance network alone (landtop needs no gene IDs)."""
    return read_network(DATA_DIR / "netmod.ini")


def load_model(network_path: str | Path, codes_path: str | Path,
               idmode: str) -> tuple[Network, tuple[str, ...]]:
    """Q2j (replaces RULE-056's positional join): node label = ORD_NETWORK, validated both ways."""
    if idmode not in IDMODE_HEADERS:
        raise ValueError(f"unknown idmode {idmode!r}; expected one of: {', '.join(IDMODES)}")
    network = read_network(network_path)
    lines = Path(codes_path).read_text(encoding="latin-1").splitlines()
    # Tab-separated with a header row: columns are found by name, and every row must have as many
    # cells as the header, so an empty cell can never shift the columns silently.
    header = [h.strip() for h in lines[0].split("\t")] if lines else []
    if not header or header[0] != "ORD_NETWORK":
        raise ModelError(f"{codes_path}: the first header column must be ORD_NETWORK")
    name = IDMODE_HEADERS[idmode]
    matches = [k for k, h in enumerate(header) if h == name or h.startswith(name + "_")]
    if len(matches) != 1:
        raise ModelError(f"{codes_path}: expected one {name} column for idmode {idmode}, found {len(matches)}")
    column = matches[0]
    ids: dict[str, str] = {}
    for n, line in enumerate(lines[1:], start=2):
        if not line.strip():
            continue
        fields = [f.strip() for f in line.split("\t")]
        if len(fields) != len(header):
            raise ModelError(f"{codes_path}: line {n} has {len(fields)} cells, the header has {len(header)}")
        if not fields[column]:
            raise ModelError(f"{codes_path}: line {n} has an empty {IDMODE_HEADERS[idmode]} cell")
        if fields[0] in ids:
            raise ModelError(f"{codes_path}: line {n} repeats ORD_NETWORK {fields[0]}")
        ids[fields[0]] = fields[column]
    missing = [label for label in network.nodes if label not in ids]
    if missing:
        raise ModelError(f"network nodes with no row in {codes_path}: {', '.join(missing[:10])}")
    extra = sorted(set(ids) - set(network.nodes))
    if extra:
        raise ModelError(f"rows of {codes_path} with no network node: {', '.join(extra[:10])}")
    return network, tuple(ids[label] for label in network.nodes)


# --------------------------------------------------------------------------- points
def _node_signals(gene_ids: Sequence[str], expr: Expression,
                  samples: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """RULE-009/054: per-node mean over the probes of its gene (exact, full-length match)."""
    if samples not in (1, 2):
        raise ValueError("samples must be 1 or 2")
    if expr.signals.shape[1] < samples:
        raise ValueError("a two-sample landscape needs an expression file with two signal columns")
    sums: dict[str, list[float]] = {}
    for gene, row in zip(expr.gene_ids, expr.signals[:, :samples].tolist()):
        acc = sums.setdefault(gene, [0.0, 0.0, 0])
        acc[0] += row[0]
        if samples == 2:
            acc[1] += row[1]
        acc[2] += 1
    n = len(gene_ids)
    exp = np.zeros(n)
    ctr = np.zeros(n) if samples == 2 else np.ones(n)   # RULE-054: one sample, control = 1
    matched = np.zeros(n, dtype=bool)
    for i, gene in enumerate(gene_ids):
        acc = sums.get(gene)
        if acc is not None:
            exp[i] = acc[0] / acc[2]
            if samples == 2:
                ctr[i] = acc[1] / acc[2]
            matched[i] = True
    return exp, ctr, matched


def landscape_points(network: Network, gene_ids: Sequence[str], expr: Expression, *, samples: int = 2,
                     build: str = "edgenode", compat_v1: bool = False) -> LandscapePoints:
    """Points handed to the landscape grid: nodes, link midpoints or both (RULE-012)."""
    if build not in BUILDS:
        raise ValueError(f"build must be one of {', '.join(BUILDS)}")
    if len(gene_ids) != len(network.nodes):
        raise ValueError("one gene ID per network node is required")
    if not compat_v1 and expr.signals.size and (expr.signals[:, :samples] < 0).any():
        # z = exp/(exp+ctr) and the 0.05-1 normalisation treat signals as amounts (2026-11-28)
        raise ValueError("signals must be non-negative (intensities, not log ratios)")
    exp, ctr, matched = _node_signals(gene_ids, expr, samples)
    keep = np.ones(len(matched), dtype=bool) if compat_v1 else matched   # Q2i; v1: kept as 0
    nodes = np.flatnonzero(keep)
    links = np.array([l for l in network.links if keep[l[0]] and keep[l[1]]], dtype=np.intp).reshape(-1, 2)

    parts = []
    if build in ("node", "edgenode"):
        parts.append((network.coords[nodes], exp[nodes], ctr[nodes], "node"))
    if build in ("edge", "edgenode"):   # RULE-011
        a, b = links[:, 0], links[:, 1]
        parts.append(((network.coords[a] + network.coords[b]) / 2, (exp[a] + exp[b]) / 2,
                      (ctr[a] + ctr[b]) / 2, "link"))
    coords = np.concatenate([p[0] for p in parts]).reshape(-1, 2)
    kinds = tuple(k for p in parts for k in [p[3]] * len(p[1]))
    not_found = tuple(gene_ids[i] for i in np.flatnonzero(~matched))
    return LandscapePoints(coords, np.concatenate([p[1] for p in parts]),
                           np.concatenate([p[2] for p in parts]), kinds, not_found)


def write_points_csv(points: LandscapePoints, path: str | Path, *, chunk: int = 100_000) -> None:
    """Rows are converted to text one slice at a time, so memory stays bounded for large sets."""
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["x", "y", "exp", "ctr", "kind"])
        for s in range(0, len(points), chunk):
            sl = slice(s, s + chunk)
            for (x, y), e, c, k in zip(points.coords[sl].tolist(), points.exp[sl].tolist(),
                                       points.ctr[sl].tolist(), points.kind[sl]):
                w.writerow([repr(x), repr(y), repr(e), repr(c), k])


RECORD_LOG_SIGNATURES = ("ViaComplex v.2.0 (landscape analysis)", "ViaComplex v.1.0 (BETA)")


def is_record_log(path: str | Path) -> bool:
    """True if the file starts like a record log ViaComplex wrote (v2, or v1.0's file_rec.log)."""
    try:   # O_NONBLOCK|O_NOFOLLOW and a regular-file check: a planted FIFO or link never blocks (V2-006)
        fd = os.open(path, os.O_RDONLY | os.O_NONBLOCK | getattr(os, "O_NOFOLLOW", 0))
        try:
            if not stat.S_ISREG(os.fstat(fd).st_mode):
                return False
            first = os.read(fd, 200).decode("latin-1").split("\n", 1)[0].strip()
        finally:
            os.close(fd)
    except OSError:
        return False
    return first in RECORD_LOG_SIGNATURES


def write_record_log(path: str | Path, not_found: Sequence[str], *, idmode: str | None, landfile: str,
                     excluded: bool = True, points_file: str | None = None) -> None:
    """RULE-068: the nodes with no data. v1.0 cut IDs to 20 characters. `excluded` says whether
    they were left out (default mode, Q2i) or kept at zero (compat_v1). Written in latin-1, the
    encoding the inputs are read with, so IDs round-trip byte for byte."""
    what = f"{idmode}(s)" if idmode else "Node(s)"
    lines = [
        "ViaComplex v.2.0 (landscape analysis)",
        "",
        "This is a record file.",
        "It gives the node(s) not found in the last data input (e.g. array file);",
        ("they were left out of the landscape, together with their links." if excluded
         else "they were kept in the landscape with zero signal (v1.0 compatibility mode)."),
        "",
        "-----------------------",
        f"{what} not found:",
        *(f"{i:7d}    {gene}" for i, gene in enumerate(not_found, start=1)),
        "-----------------------",
        f"Data analysis plotted at: {landfile}",
        *([f"Landscape points written to: {points_file}"] if points_file else []),
    ]
    Path(path).write_text("\n".join(lines) + "\n", encoding="latin-1", errors="replace")
