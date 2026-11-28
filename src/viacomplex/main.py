"""The `viacomplex` command: `viacomplex stat|land|landtop|about|version …` (Phase 4).

Replaces ViaComplex_cl.f90's interactive prompt (RULE-033, RULE-036, RULE-062) and the session
state in ViaComplexGlobals.f90: every v1.0 `set` parameter is an option of the command that uses
it, with v1.0's name, default and range (brief Q7). There is no REPL and no `ls` (Q8). The
reference files ship inside the package, so v1.0's startup check for them (RULE-035) is gone.

`set` → option (each has v1.0's default):

| v1.0 `set` | option | commands |
|---|---|---|
| nboot | --nboot | stat |
| fdrcut | --fdrcut | stat |
| idmode | --idmode | stat, land |
| statfile | --statfile | stat |
| samp | --samples (alias --samp) | land |
| build | --build | land |
| contrast, zoom, smoothness, resolution | same names | land, landtop |
| clockw | --clockw | land, landtop |
| type3d | --plot-type (alias --type3d) | land, landtop |
| landfile | --landfile | land, landtop |
| xname, yname, zname | same names | land, landtop |
| gmmodel | `landtop gmmodel` / no network | landtop |
"""

from __future__ import annotations

import argparse
import sys
from importlib.metadata import PackageNotFoundError, version

from viacomplex._cli import Parser, run
from viacomplex.cli import add_stat_command
from viacomplex.land_cli import add_land_command
from viacomplex.landtop_cli import add_landtop_command
from viacomplex.legacy_texts import ABOUT_V1, CITATIONS_V1

PROG = "viacomplex"
try:   # one version string: the installed package metadata (review M3)
    VERSION = version("viacomplex")
except PackageNotFoundError:   # running from a source tree without installing
    VERSION = "2.0.0.dev0"
USAGE_HINT = "Run 'viacomplex <command> --help' for the options of a command, or 'viacomplex help'."
HEADER = f"""ViaComplex {VERSION} (Python rewrite of ViaComplex V.1.0, 2009).
Commands: stat (gene-set statistics), land (expression landscape), landtop (topological overlap).
Run `viacomplex <command> --help` for options. Licence: GNU GPL version 3 or (at your option)
any later version; see COPYING.

"""
ABOUT = HEADER + ABOUT_V1 + "\n"          # v1.0 text, verbatim (RULE-033: about, citations)
CITATIONS = CITATIONS_V1 + "\n"


def build_parser() -> argparse.ArgumentParser:
    parser = Parser(prog=PROG, description="ViaComplex: landscape analysis of gene networks.")
    parser.add_argument("--version", action="version", version=f"{PROG} {VERSION}")
    commands = parser.add_subparsers(dest="command", required=True, parser_class=Parser)
    add_stat_command(commands)
    add_land_command(commands)
    add_landtop_command(commands)
    for name, text, what in (("about", ABOUT, "what ViaComplex is"),
                             ("citations", CITATIONS, "papers to cite"),
                             ("version", f"{PROG} {VERSION}\n", "print the version")):
        commands.add_parser(name, help=what).set_defaults(handler=_printer(text))
    helper = commands.add_parser("help", help="help on a command (v1.0's `help [command]`)")
    helper.add_argument("topic", nargs="?", help="a command name")
    helper.set_defaults(handler=lambda args: _help(commands, parser, args.topic))
    return parser


def _printer(text: str):
    def handler(_args) -> int:
        print(text, end="")
        return 0
    return handler


def _help(commands, parser: argparse.ArgumentParser, topic: str | None) -> int:
    if topic is None:
        parser.print_help()
        return 0
    if topic not in commands.choices:
        from viacomplex._cli import UsageError
        raise UsageError(f"no command {topic!r}; commands: {', '.join(commands.choices)}")
    commands.choices[topic].print_help()
    return 0


def main(argv: list[str] | None = None) -> int:
    return run(PROG, build_parser(), lambda args: args.handler(args), argv, USAGE_HINT)


if __name__ == "__main__":
    sys.exit(main())
