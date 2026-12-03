"""Command line: `viacomplex stat <expression> [gfagfile] [options]`.

Replaces the interactive `set ...` / `stat ...` session of v1.0 for the statistics command.
Rules: RULE-037 (nboot), RULE-038 (fdrcut), RULE-043/Q5 (output may not overwrite an input or
an .ini file), RULE-044/046 (idmode and its GFAG list), RULE-066/067 (errors write nothing;
success replaces the output).

Exit codes: 0 success; 1 an input could not be read or is malformed, or the report could not
be written; 2 invalid command line (including an unusable --statfile, checked before any work).
"""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

from viacomplex._cli import (EXIT_INPUT, Parser, add_expression_options, check_output, input_error,
                             load_expression, match_versions, run)
from viacomplex.io import IDMODES, InputFormatError, gfag_file_for, read_gfags
from viacomplex.report import write_stat_csv
from viacomplex.stats import analyze

NBOOT_MIN, NBOOT_MAX, NBOOT_DEFAULT = 1000, 100000, 5000   # RULE-037
FDRCUT_DEFAULT = 0.05                                      # RULE-038
PROG = "viacomplex"
USAGE = ("viacomplex stat <expression> [gfagfile] [--nboot N] [--fdrcut F] [--idmode MODE] "
         "[--statfile PATH] [--seed N] [--exp COLS --ctr COLS] [--log2] ...")


def _nboot(text: str) -> int:
    try:
        value = int(text)
    except ValueError:
        raise argparse.ArgumentTypeError(f"must be a whole number, got {text!r}") from None
    if not NBOOT_MIN <= value <= NBOOT_MAX:
        raise argparse.ArgumentTypeError(f"must be between {NBOOT_MIN} and {NBOOT_MAX}, got {value}")
    return value


def _fdrcut(text: str) -> float:
    try:
        value = float(text)
    except ValueError:
        raise argparse.ArgumentTypeError(f"must be a number, got {text!r}") from None
    if math.isnan(value) or not 0.0 <= value <= 1.0:
        raise argparse.ArgumentTypeError(f"must be between 0 and 1, got {text!r}")
    return value


def _seed(text: str) -> int:
    try:
        value = int(text)
    except ValueError:
        raise argparse.ArgumentTypeError(f"must be a non-negative whole number, got {text!r}") from None
    if value < 0:
        raise argparse.ArgumentTypeError(f"must be a non-negative whole number, got {text!r}")
    return value


def build_parser() -> argparse.ArgumentParser:
    parser = Parser(prog=PROG, description="ViaComplex gene-set (GFAG) analysis.")
    commands = parser.add_subparsers(dest="command", required=True, parser_class=Parser)
    add_stat_command(commands)
    return parser


def add_stat_command(commands) -> argparse.ArgumentParser:
    """Register `stat` on a subparsers object; the unified `viacomplex` command uses this too."""
    stat = commands.add_parser(
        "stat", help="activity and diversity statistics of each GFAG",
        description="Compare the activity (N_Alpha) and diversity (H_Alpha) of each GFAG between "
                    "two arrays against a bootstrap null, with FDR-controlled flags.")
    stat.add_argument("expression", type=Path,
                      help="expression file: header, then 'probe gene signal1 signal2' lines, or "
                           "any table with the columns named by --exp and --ctr")
    stat.add_argument("gfagfile", type=Path, nargs="?",
                      help="gene-set list: header, then 'group gene' lines, or a .gmt file (MSigDB, "
                           "Enrichr) (default: the bundled 2009 list for --idmode)")
    stat.add_argument("--nboot", type=_nboot, default=NBOOT_DEFAULT,
                      help=f"bootstrap replicates, {NBOOT_MIN}-{NBOOT_MAX} (default {NBOOT_DEFAULT})")
    stat.add_argument("--fdrcut", type=_fdrcut, default=FDRCUT_DEFAULT,
                      help=f"false discovery rate, 0-1 (default {FDRCUT_DEFAULT})")
    stat.add_argument("--idmode", choices=IDMODES, default="symbol",
                      help="gene ID namespace of the bundled GFAG list (default symbol)")
    stat.add_argument("--statfile", type=Path, default=Path("stat.csv"),
                      help="output report (default stat.csv)")
    stat.add_argument("--seed", type=_seed, help="bootstrap seed (default: random, written in the report)")
    add_expression_options(stat, one_sample=False)
    # Q4: reproduce v1.0 output, defects included. For equivalence tests only.
    stat.add_argument("--compat-v1", action="store_true", help=argparse.SUPPRESS)
    stat.set_defaults(handler=_stat)
    return stat


def _stat(args: argparse.Namespace) -> int:
    if args.gfagfile is not None:   # an explicit list overrides --idmode (RULE-046)
        gfag_path = args.gfagfile
    else:   # v1: both Ensembl modes used the symbol list (RULE-046)
        mode = "symbol" if args.compat_v1 and args.idmode in ("emblpeptide", "emblgene") else args.idmode
        gfag_path = gfag_file_for(mode)
    check_output(args.statfile, [args.expression, gfag_path], "--statfile")  # RULE-043/Q5

    try:
        expr, signals = load_expression(args, samples=2)
    except (OSError, InputFormatError) as exc:
        return input_error(PROG, args.expression, exc)
    try:
        gfags = read_gfags(gfag_path)
    except (OSError, InputFormatError) as exc:
        return input_error(PROG, gfag_path, exc)
    expr, genes = match_versions(args, expr, [gene for _, gene in gfags])
    gfags = [(group, gene) for (group, _), gene in zip(gfags, genes)]

    result = analyze(expr, gfags, nboot=args.nboot, fdrcut=args.fdrcut, seed=args.seed,
                     compat_v1=args.compat_v1)
    try:
        write_stat_csv(result, args.statfile, labels=expr.labels, fdrcut=args.fdrcut,
                       signals=signals)
    except OSError as exc:
        print(f"viacomplex: error: cannot write the report {args.statfile}: "
              f"{exc.strerror or exc}. Any previous report is unchanged.", file=sys.stderr)
        return EXIT_INPUT
    print(f"{len(result.rows)} GFAGs analysed; {result.n_matched} of {result.n_gfag_rows} list rows "
          f"matched. Results written to {args.statfile} (bootstrap seed {result.seed}).")
    if result.duplicates:   # RULE-053 (reviewed: count once)
        shown = ", ".join(f"{g} {gene}" for g, gene in result.duplicates[:5])
        more = f" and {len(result.duplicates) - 5} more" if len(result.duplicates) > 5 else ""
        print(f"warning: {len(result.duplicates)} repeated (group, gene) row(s) in {gfag_path} were "
              f"counted once: {shown}{more}.", file=sys.stderr)
    if result.not_found:
        print(f"warning: {len(result.not_found)} gene(s) of the GFAG list are not in the expression "
              f"file; they are listed at the end of the report.", file=sys.stderr)
    return 0


def main(argv: list[str] | None = None) -> int:
    return run(PROG, build_parser(), _stat, argv, USAGE)


if __name__ == "__main__":
    sys.exit(main())
