"""Command line: `viacomplex-land land <expression> [network] --points out.csv`.

Phase 2 writes the landscape point set; the figure arrives in Phase 3 and the commands merge into
`viacomplex` in Phase 4. Rules: RULE-041 (samples, default 1), RULE-045 (build, default edgenode),
RULE-055 (built-in model unless a network is given), RULE-066 (errors write nothing), RULE-068.

Exit codes (viacomplex._cli): 0 success; 1 an input could not be read or is malformed, or an
output could not be written; 2 invalid command line.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from viacomplex._cli import (EXIT_INPUT, Parser, StagedWrite, UsageError, add_expression_options,
                             check_output, commit_all, check_optional_output, input_error,
                             load_expression, match_versions, run)
from viacomplex.io import InputFormatError
from viacomplex.land import (BUILDS, IDMODES, ModelError, landscape_points, load_builtin_model,
                             is_record_log, write_points_csv, write_record_log)
from viacomplex.grid import LandscapeError, rasterise
from viacomplex.network import NetworkFormatError, read_network
from viacomplex.render import Caption, add_figure_options, draw, figure_path, settings_from, style_from

PROG = "viacomplex-land"


def build_parser() -> argparse.ArgumentParser:
    parser = Parser(prog=PROG, description="ViaComplex landscape analysis of a gene network.")
    commands = parser.add_subparsers(dest="command", required=True, parser_class=Parser)
    add_land_command(commands)
    return parser


def add_land_command(commands) -> argparse.ArgumentParser:
    """Register `land` on a subparsers object; the unified `viacomplex` command uses this too."""
    land = commands.add_parser(
        "land", help="expression landscape of a network",
        description="Map expression onto the built-in genome-maintenance network, or onto a "
                    "network of your own (an edge table, Medusa or Pajek file), and draw the landscape figure (optionally also "
                    "write the landscape points with --points).")
    land.add_argument("expression", type=Path, help="expression file: header, then "
                      "'probe gene signal1 [signal2]' lines, or any table with the columns named by "
                      "--exp (and --ctr)")
    land.add_argument("network", type=Path, nargs="?",
                      help="network: an edge table (gene_a gene_b gene_a_x gene_a_y gene_b_x gene_b_y), "
                           "Medusa or Pajek (default: the built-in model)")
    land.add_argument("--samples", "--samp", type=int, choices=(1, 2), default=1,   # v1.0 `set samp`
                      help="signal columns: 1 (control fixed at 1) or 2 (default 1)")
    land.add_argument("--build", choices=BUILDS, default="edgenode",
                      help="points from nodes, links or both (default edgenode)")
    land.add_argument("--idmode", choices=IDMODES, default="symbol",
                      help="gene ID namespace of the built-in model (default symbol)")
    land.add_argument("--points", type=Path, help="also write the landscape points as CSV")
    land.add_argument("--record-log", type=Path, default=Path("file_rec.log"),
                      help="log of nodes with no data; written when there are any, removed when "
                           "a run has none (default file_rec.log)")
    add_expression_options(land, one_sample=True)
    add_figure_options(land)
    land.add_argument("--compat-v1", action="store_true", help=argparse.SUPPRESS)
    land.set_defaults(handler=_land, prog_name=land.prog)
    return land


def _land(args: argparse.Namespace) -> int:
    PROG = getattr(args, "prog_name", globals()["PROG"])   # "viacomplex land" under the unified command
    inputs = [args.expression] + ([args.network] if args.network else [])
    landfile = figure_path(args)
    style = style_from(args)   # usage errors before any work
    check_output(landfile, inputs, "--landfile")
    if args.points is not None:
        check_output(args.points, inputs, "--points")
        if args.points.resolve() == landfile.resolve():
            raise UsageError("--points and --landfile must be different files")
    # The log is needed only when nodes are missing: check its safety now, its writability later.
    check_optional_output(args.record_log, inputs, "--record-log")
    if args.record_log.resolve() in {landfile.resolve()} | ({args.points.resolve()} if args.points else set()):
        raise UsageError("--record-log must differ from the other outputs")

    try:
        expr, signals = load_expression(args, samples=args.samples)
    except (OSError, InputFormatError) as exc:
        return input_error(PROG, args.expression, exc)
    try:
        if args.network is None:
            network, gene_ids = load_builtin_model(args.idmode)
        else:
            network = read_network(args.network)
            gene_ids = network.nodes   # RULE-055: labels are the IDs; idmode is ignored
    except (OSError, NetworkFormatError, ModelError) as exc:
        return input_error(PROG, args.network or "built-in model", exc)
    expr, gene_ids = match_versions(args, expr, list(gene_ids))

    points = landscape_points(network, gene_ids, expr, samples=args.samples, build=args.build,
                              compat_v1=args.compat_v1)
    if len(points.not_found) == len(network.nodes) and not args.compat_v1:
        hint = "check --idmode" if args.network is None else "check the node names"
        return input_error(PROG, args.expression, LandscapeError(
            f"no node of the network matched the expression file ({hint}); nothing to draw"))
    try:   # Phase 3: grid (RULE-013..024) then figure
        landscape = rasterise(points.coords, (points.exp, points.ctr), settings_from(args),
                              mode="two_sample" if args.samples == 2 else "one_sample",
                              compat_v1=args.compat_v1)
    except LandscapeError as exc:
        return input_error(PROG, args.expression, exc)
    caption = Caption(overlap=False, builtin_model=args.network is None, build=args.build,
                      settings=settings_from(args), signals=signals)
    # Stage every output before replacing any, so a failure leaves all existing files as they were.
    staged: list[StagedWrite] = []
    try:
        if points.not_found:
            staged.append(StagedWrite(args.record_log, lambda p: write_record_log(
                p, points.not_found, idmode=None if args.network else args.idmode,
                landfile=str(landfile), excluded=not args.compat_v1,
                points_file=str(args.points) if args.points else None)))
        if args.points is not None:
            staged.append(StagedWrite(args.points, lambda p: write_points_csv(points, p)))
        staged.append(StagedWrite(landfile, lambda p: draw(
            landscape, p, caption, clockw=args.clockw, plot_type=args.plot_type,
            names=(args.xname, args.yname, args.zname), fmt=landfile.suffix.lstrip(".").lower(),
            palette=args.palette, style=style)))
        commit_all(staged)   # log, points, then the figure (the main output) last
    except MemoryError:
        for s in staged:
            s.discard()
        print(f"{PROG}: error: not enough memory to build this landscape. Nothing was written.",
              file=sys.stderr)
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

    if not points.not_found and args.record_log.exists():
        # A log from an earlier run would describe the wrong data; remove it only if ViaComplex
        # wrote it (review H1: never delete a user's file that merely sits at that path).
        if is_record_log(args.record_log):
            try:
                args.record_log.unlink()
                print(f"note: removed the record log of an earlier run ({args.record_log}); every "
                      f"node had data this time.", file=sys.stderr)
            except OSError as exc:
                print(f"warning: could not remove the earlier record log {args.record_log}: "
                      f"{exc.strerror or exc}", file=sys.stderr)
        else:
            print(f"note: {args.record_log} exists but is not a ViaComplex record log; left as is.",
                  file=sys.stderr)

    mode = "two-sample" if args.samples == 2 else "one-sample (control fixed at 1)"
    print(f"Landscape of {len(points)} points ({points.n_nodes} nodes, {len(points) - points.n_nodes} "
          f"links; {mode}) drawn to {landfile}" + (f"; points written to {args.points}." if args.points else "."))
    if points.not_found:
        print(f"warning: {len(points.not_found)} of {len(network.nodes)} nodes have no data "
              f"({'kept at zero' if args.compat_v1 else 'left out with their links'}); "
              f"see {args.record_log}.", file=sys.stderr)
    return 0


def main(argv: list[str] | None = None) -> int:
    return run(PROG, build_parser(), _land, argv)


if __name__ == "__main__":
    sys.exit(main())
