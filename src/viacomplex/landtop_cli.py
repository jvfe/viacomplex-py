"""Command line: `viacomplex-landtop [network] --points out.csv`.

Phase 2 writes the topological-overlap point set; the figure arrives in Phase 3 and the commands
merge into `viacomplex` in Phase 4. With no network, or the word `gmmodel` (v1.0's
`landtop gmmodel`), the built-in genome-maintenance model is used.

Exit codes (viacomplex._cli): 0 success; 1 the network could not be read or is malformed, or the
output could not be written; 2 invalid command line.
"""

from __future__ import annotations

import argparse
import csv
import sys
from collections.abc import Iterable
from pathlib import Path

from viacomplex._cli import (EXIT_INPUT, Parser, StagedWrite, UsageError, check_output, commit_all,
                             input_error, run)
from viacomplex.land import ModelError, load_builtin_network
from viacomplex.network import NetworkFormatError, read_network
from viacomplex.grid import LandscapeError, rasterise, rasterise_blocks
from viacomplex.render import Caption, add_figure_options, draw, figure_path, settings_from, style_from
from viacomplex.topology import OverlapPoints, iter_overlap_points, max_overlap_pairs, overlap_points

PROG = "viacomplex-landtop"
BUILTIN = "gmmodel"


def build_parser() -> argparse.ArgumentParser:
    parser = Parser(prog=PROG, description="Topological overlap landscape of a gene network.")
    _add_arguments(parser)
    return parser


def add_landtop_command(commands) -> argparse.ArgumentParser:
    """Register `landtop` on a subparsers object; the unified `viacomplex` command uses this too."""
    p = commands.add_parser("landtop", help="topological-overlap landscape of a network",
                            description="Topological overlap (Ravasz) landscape of a network (edge "
                                        "table, Medusa or Pajek), or of the built-in model ('gmmodel'; use "
                                        "./gmmodel for a file of that name).")
    _add_arguments(p)
    p.set_defaults(handler=_landtop, prog_name=p.prog)
    return p


def _add_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("network", nargs="?", default=BUILTIN,
                        help="network: an edge table (gene_a gene_b gene_a_x gene_a_y gene_b_x "
                             "gene_b_y), Medusa or Pajek; or 'gmmodel' for the built-in model (default)")
    parser.add_argument("--points", type=Path, help="also write the overlap points as CSV")
    parser.add_argument("--max-points", type=_positive_int, default=MAX_POINTS_DEFAULT, metavar="N",
                        help="refuse a network that could give more than N overlap points "
                             f"(default {MAX_POINTS_DEFAULT:,}); the count grows with the square "
                             "of the node degrees")
    add_figure_options(parser)
    parser.add_argument("--compat-v1", action="store_true", help=argparse.SUPPRESS)


MAX_POINTS_DEFAULT = 10_000_000   # V2-005: ~330 MB of --points CSV, about half a minute


def _positive_int(text: str) -> int:
    try:
        value = int(text)
    except ValueError:
        raise argparse.ArgumentTypeError(f"not an integer: {text!r}") from None
    if value < 1:
        raise argparse.ArgumentTypeError("must be at least 1")
    return value


def write_overlap_csv(blocks: Iterable[OverlapPoints], path: str | Path) -> int:
    """Stream blocks of points to CSV (header x,y,to,i,j; i, j are 0-based node indices in the
    network's node order). Memory stays at one block. Returns the number of rows written."""
    rows = 0
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["x", "y", "to", "i", "j"])
        for points in ([blocks] if isinstance(blocks, OverlapPoints) else blocks):
            for (x, y), v, (i, j) in zip(points.coords.tolist(), points.value.tolist(),
                                         points.pairs.tolist()):
                w.writerow([repr(x), repr(y), repr(v), i, j])
            rows += len(points)
    return rows


def _landtop(args: argparse.Namespace) -> int:
    PROG = getattr(args, "prog_name", globals()["PROG"])   # "viacomplex landtop" under the unified command
    builtin = args.network == BUILTIN
    source = None if builtin else Path(args.network)
    inputs = [] if builtin else [source]
    landfile = figure_path(args)
    style = style_from(args)   # usage errors before any work
    check_output(landfile, inputs, "--landfile")
    if args.points is not None:
        check_output(args.points, inputs, "--points")
        if args.points.resolve() == landfile.resolve():
            raise UsageError("--points and --landfile must be different files")
    try:
        network = load_builtin_network() if builtin else read_network(source)
    except (OSError, NetworkFormatError, ModelError) as exc:
        return input_error(PROG, source or "built-in model", exc)
    bound = max_overlap_pairs(network)
    if bound > args.max_points:   # V2-005: checked before any work or any byte is written
        raise UsageError(f"this network could give up to {bound:,} overlap points, more than "
                         f"--max-points {args.max_points:,}; raise --max-points to draw it anyway")
    print(f"{len(network.nodes)} nodes, {len(network.links)} links: computing topological overlap...")
    written = [0]

    def write(tmp: str) -> None:
        written[0] = write_overlap_csv(iter_overlap_points(network, compat_v1=args.compat_v1), tmp)

    staged: list[StagedWrite] = []
    try:
        if args.points is not None:
            staged.append(StagedWrite(args.points, write))
        try:
            if args.compat_v1:   # v1.0's float32 path needs every point at once (test use only)
                points = overlap_points(network, compat_v1=True)
                written[0] = len(points)
                landscape = rasterise(points.coords, (points.value,), settings_from(args),
                                      mode="overlap", compat_v1=True)
            else:   # stream the pairs block by block: memory stays bounded (D-22, review H2)
                def blocks():
                    written[0] = 0
                    for pts in iter_overlap_points(network):
                        written[0] += len(pts)
                        yield pts.coords, (pts.value,)
                landscape = rasterise_blocks(blocks, settings_from(args), mode="overlap",
                                             pairs_once=True)
        except LandscapeError as exc:
            for s in staged:
                s.discard()
            return input_error(PROG, source or "built-in model", exc)
        caption = Caption(overlap=True, builtin_model=builtin, settings=settings_from(args))
        staged.append(StagedWrite(landfile, lambda p: draw(
            landscape, p, caption, clockw=args.clockw, plot_type=args.plot_type,
            names=(args.xname, args.yname, args.zname), fmt=landfile.suffix.lstrip(".").lower(),
            palette=args.palette, style=style)))
        commit_all(staged)
    except MemoryError:
        for s in staged:
            s.discard()
        print(f"{PROG}: error: not enough memory for this network's overlap pairs. Nothing was "
              f"written.", file=sys.stderr)
        return EXIT_INPUT
    except OSError as exc:
        for s in staged:
            s.discard()
        print(f"{PROG}: error: cannot write output: {exc.strerror or exc}", file=sys.stderr)
        return EXIT_INPUT
    except BaseException:   # anything else (a plotting error, Ctrl-C): leave no temporary files
        for s in staged:
            s.discard()
        raise
    print(f"Topological overlap landscape of {written[0]} points drawn to {landfile}"
          + (f"; points written to {args.points}." if args.points else "."))
    return 0


def main(argv: list[str] | None = None) -> int:
    return run(PROG, build_parser(), _landtop, argv)


if __name__ == "__main__":
    sys.exit(main())
