"""Helpers shared by the viacomplex command lines (stat, land, landtop): argument errors, output
checks and atomic writes. Phase 4 merges the commands; this module is their common ground.

Exit codes: 0 success; 1 an input could not be read or is malformed, or an output could not be
written; 2 invalid command line (including an unusable output path, checked before any work).
"""

from __future__ import annotations

import argparse
import errno
import os
import stat
import sys
import tempfile
from collections.abc import Callable, Iterable
from pathlib import Path

from viacomplex.io import (Columns, Expression, adjust_signals, looks_log_scaled, read_expression,
                           strip_ensembl_versions)

EXIT_OK, EXIT_INPUT, EXIT_USAGE = 0, 1, 2


class UsageError(Exception):
    """A command-line problem: reported with exit code 2, before any work is done. `prog` names
    the (sub)command whose parser raised it, so messages read `viacomplex stat: error: …`."""

    def __init__(self, message: str, prog: str | None = None) -> None:
        super().__init__(message)
        self.prog = prog


class Parser(argparse.ArgumentParser):
    """ArgumentParser that raises UsageError instead of exiting, and never accepts abbreviations."""

    def __init__(self, *args, **kwargs) -> None:
        kwargs.setdefault("allow_abbrev", False)
        super().__init__(*args, **kwargs)

    def error(self, message: str):
        raise UsageError(message, prog=self.prog)


def run(prog: str, parser: argparse.ArgumentParser, handler: Callable[[argparse.Namespace], int],
        argv: list[str] | None, usage_hint: str | None = None) -> int:
    """Parse, dispatch, and turn UsageError into exit code 2. `--help` returns 0."""
    try:
        args = parser.parse_args(argv)
    except UsageError as exc:
        return usage_error(exc.prog or prog, exc, usage_hint)
    except SystemExit as exc:   # --help / --version
        return int(exc.code or 0) if isinstance(exc.code, int) or exc.code is None else EXIT_USAGE
    try:
        return handler(args)
    except UsageError as exc:
        return usage_error(exc.prog or getattr(args, "prog_name", prog), exc, usage_hint)
    except KeyboardInterrupt:   # staged outputs have already discarded their temporary files
        print(f"{prog}: interrupted; nothing was written.", file=sys.stderr)
        return 130
    except BrokenPipeError:     # e.g. `viacomplex about | head -1`
        return 0


def usage_error(prog: str, exc: Exception, usage_hint: str | None = None) -> int:
    print(f"{prog}: error: {exc}", file=sys.stderr)
    if usage_hint:
        print(usage_hint, file=sys.stderr)
    return EXIT_USAGE


def check_optional_output(path: Path, inputs: Iterable[Path], option: str) -> None:
    """For an output that may not be written (e.g. a log written only when needed): protect the
    inputs and reject a directory or a missing parent before any work; writability is checked
    when it is written."""
    protect_inputs(path, inputs, option)
    target = path.resolve()
    if target.is_dir():
        raise UsageError(f"{option} is a directory: {path}")
    if not target.parent.is_dir():
        raise UsageError(f"the directory for {option} does not exist: {path}")


def input_error(prog: str, path: Path | str, exc: Exception) -> int:
    reason = exc.strerror if isinstance(exc, OSError) and exc.strerror else str(exc)
    print(f"{prog}: error: {path}: {reason}. Nothing was written.", file=sys.stderr)
    return EXIT_INPUT


def protect_inputs(path: Path, inputs: Iterable[Path], option: str) -> None:
    """RULE-043/Q5: an output may not be an input (symlinks and hard links included) or an .ini.
    Security (SEC-011 class, 2026-11-28): an output path that is itself a symbolic link is refused,
    so a link planted in a received working directory (e.g. `plot.pdf -> ~/.bashrc`) can never make
    a run overwrite the file it points to."""
    if Path(path).is_symlink():
        raise UsageError(f"refusing to write {option} through a symbolic link: {path}")
    linked = linked_directory(path)
    if linked is not None:   # V2-007: a link in a directory of the path is refused too
        raise UsageError(f"refusing to write {option} through the symbolically linked directory "
                         f"{linked}: {path}")
    special = special_file(path)
    if special:              # V2-006: a FIFO or device at the output path would block or misbehave
        raise UsageError(f"{option} exists and is not a regular file ({special}): {path}")
    target = path.resolve()
    if path.suffix.lower() == ".ini" or target.suffix.lower() == ".ini":
        raise UsageError(f"refusing to write {option} to an .ini file: {path}")
    for source in inputs:
        same = target == source.resolve() or (
            target.exists() and source.exists() and os.path.samefile(target, source))
        if same:
            raise UsageError(f"refusing to overwrite the input file {source} ({option})")


def check_output(path: Path, inputs: Iterable[Path], option: str) -> None:
    """protect_inputs, and the output can be written there: not a directory, its directory exists
    and is writable. Run before any work, so a bad path never wastes a computation."""
    protect_inputs(path, inputs, option)
    target = path.resolve()
    if target.is_dir():
        raise UsageError(f"{option} is a directory: {path}")
    if not target.parent.is_dir():
        raise UsageError(f"the directory for {option} does not exist: {path}")
    if not os.access(target.parent, os.W_OK | os.X_OK):
        raise UsageError(f"no permission to write in the directory of {option}: {path}")


class StagedWrite:
    """Write one output to a temporary file next to it; `commit()` renames it into place.
    Several outputs can be staged first and committed together, so a failure while producing any
    of them leaves every existing file untouched. An existing file keeps its permissions; a new
    one gets the usual 0666 & ~umask (see _mode_for)."""

    def __init__(self, path: str | Path, writer: Callable[[str], None]) -> None:
        refuse_symlink(path)
        # resolve the directory, not the final component: a link there is refused, never followed
        self.target = Path(path).absolute().parent.resolve() / Path(path).name
        fd, self.tmp = tempfile.mkstemp(dir=self.target.parent, prefix=f".{self.target.name}.",
                                        suffix=".tmp")
        try:
            os.close(fd)
            writer(self.tmp)
            with open(self.tmp, "rb+") as fh:
                os.fsync(fh.fileno())
                os.fchmod(fh.fileno(), _mode_for(self.target))
        except BaseException:
            self.discard()
            raise

    def commit(self) -> None:
        try:
            refuse_symlink(self.target)   # a link created after staging is refused too
            os.replace(self.tmp, self.target)
        except BaseException:
            self.discard()
            raise

    def discard(self) -> None:
        Path(self.tmp).unlink(missing_ok=True)


def refuse_symlink(path: str | Path) -> None:
    """Raise if `path`, or a directory in it, is a symbolic link (SEC-011 class, V2-007): outputs
    are never written through links."""
    if Path(path).is_symlink() or linked_directory(path) is not None:
        raise OSError(errno.ELOOP, "refusing to write through a symbolic link", str(path))


def linked_directory(path: str | Path) -> Path | None:
    """The first directory in `path` (as given, or from the current directory) that is a symbolic
    link not owned by root, else None. Root-owned links (e.g. /tmp -> /private/tmp on macOS,
    /home -> /var/home) cannot be planted by another user and are allowed (V2-007)."""
    p = Path(path)
    if not p.is_absolute():
        p = Path.cwd() / p          # os.getcwd() is already resolved: only the typed part is walked
        start = len(Path.cwd().parts)
    else:
        start = 1
    current = Path(*p.parts[:start])
    for part in p.parts[start:-1]:
        current = current / part
        if part in ("", "."):
            continue
        try:
            st = os.lstat(current)
        except FileNotFoundError:
            return None             # a missing directory is reported by the caller
        if stat.S_ISLNK(st.st_mode) and st.st_uid != 0:
            return current
    return None


def special_file(path: str | Path) -> str:
    """'' if `path` is missing or a regular file, else what it is (V2-006)."""
    try:
        mode = os.lstat(path).st_mode
    except FileNotFoundError:
        return ""
    if stat.S_ISREG(mode) or stat.S_ISLNK(mode) or stat.S_ISDIR(mode):
        return ""                   # links and directories have their own messages
    return {stat.S_IFIFO: "a FIFO", stat.S_IFSOCK: "a socket", stat.S_IFCHR: "a device",
            stat.S_IFBLK: "a device"}.get(stat.S_IFMT(mode), "a special file")


def atomic_write(path: str | Path, writer: Callable[[str], None]) -> None:
    """Write one output atomically (see StagedWrite)."""
    StagedWrite(path, writer).commit()


def commit_all(staged: list[StagedWrite]) -> None:
    """Rename staged outputs into place in order; on failure, discard those not yet committed."""
    for k, s in enumerate(staged):
        try:
            s.commit()
        except BaseException:
            for rest in staged[k + 1:]:
                rest.discard()
            raise


def _read_umask() -> int:
    mask = os.umask(0o022)   # the only way to read it; done once, at import (V2-012)
    os.umask(mask)
    return mask


_UMASK = _read_umask()


def _mode_for(target: Path) -> int:
    """An existing output keeps its read/write/execute bits, never setuid, setgid or sticky, and
    never more than the umask allows (V2-008); a new one gets 0666 & ~umask."""
    try:
        return stat.S_IMODE(os.lstat(target).st_mode) & 0o777 & ~_UMASK
    except FileNotFoundError:
        return 0o666 & ~_UMASK


# --- expression columns and signals (stat, land; new in v2) -------------------------------------

def _column_names(text: str) -> tuple[str, ...]:
    names = tuple(part.strip() for part in text.split(","))
    if not all(names):
        raise argparse.ArgumentTypeError(f"expected comma-separated column names, got {text!r}")
    return names


def _non_negative(text: str) -> float:
    try:
        value = float(text)
    except ValueError:
        raise argparse.ArgumentTypeError(f"must be a number, got {text!r}") from None
    if not (value >= 0 and value != float("inf")):
        raise argparse.ArgumentTypeError(f"must be a non-negative number, got {text!r}")
    return value


def add_expression_options(parser: argparse.ArgumentParser, *, one_sample: bool) -> None:
    """--exp/--ctr/--gene-col choose columns by header name; --log2, --min-signal and --pseudocount
    prepare the signals. With none of them, v1.0's layout and values are read unchanged."""
    g = parser.add_argument_group(
        "expression columns and signals",
        "By default the file is read in v1.0's layout: probe, gene, experiment, control. For a "
        "gene x samples matrix (e.g. RNA-seq) name the columns instead; replicates are averaged.")
    g.add_argument("--exp", type=_column_names, metavar="COLS",
                   help="experiment column(s) by header name, comma-separated")
    g.add_argument("--ctr", type=_column_names, metavar="COLS",
                   help="control column(s) by header name, comma-separated"
                        + (" (with --samp 2)" if one_sample else ""))
    g.add_argument("--gene-col", metavar="NAME",
                   help="gene ID column, with --exp (default: the first column)")
    g.add_argument("--log2", action="store_true",
                   help="the signals are log2 values: use 2^x (for log2(x+1) data this equals "
                        "--pseudocount 1)")
    g.add_argument("--min-signal", type=_non_negative, metavar="S",
                   help="leave out rows whose signals are all below S (off by default)")
    g.add_argument("--pseudocount", type=_non_negative, metavar="C", default=0.0,
                   help="add C to every signal (default 0)")
    g.add_argument("--keep-versions", action="store_true",
                   help="match Ensembl IDs with their version suffix (by default ENSG00000141510.17 "
                        "is matched as ENSG00000141510)")


def load_expression(args: argparse.Namespace, samples: int):
    """Check the expression options (UsageError), read the file and prepare its signals.
    Returns (Expression, note): the note describes the preparation for the report or caption ('' when
    there is none). Warnings go to stderr. Raises OSError / InputFormatError from the reader."""
    named = args.exp is not None or args.ctr is not None or args.gene_col is not None
    prepared = args.log2 or args.min_signal is not None or args.pseudocount > 0 or args.keep_versions
    if args.compat_v1 and (named or prepared):
        raise UsageError("--compat-v1 reads v1.0's layout and values only; drop --exp, --ctr, "
                         "--gene-col, --log2, --min-signal, --pseudocount and --keep-versions")
    columns = None
    if named:
        if args.exp is None:
            raise UsageError("--ctr and --gene-col need --exp (the experiment column(s))")
        if samples == 2 and args.ctr is None:
            raise UsageError("--exp needs --ctr for a two-sample comparison")
        if samples == 1 and args.ctr is not None:
            raise UsageError("--ctr needs --samp 2 (one-sample landscapes have no control)")
        columns = Columns(exp=args.exp, ctr=args.ctr or (), gene=args.gene_col)

    expr = read_expression(args.expression, samples=samples, nonnegative=not args.compat_v1,
                           columns=columns, log2=args.log2)
    if args.compat_v1:
        return expr, ""
    if columns is None and expr.extra_columns:
        extra = ", ".join(expr.extra_columns[:5]) + (", ..." if len(expr.extra_columns) > 5 else "")
        print(f"warning: {args.expression} has {len(expr.extra_columns) + 4} columns, but only the "
              f"first four are read (probe, gene, experiment, control); ignored: {extra}. For a gene x "
              f"samples matrix (e.g. RNA-seq), choose the columns with --exp and --ctr.", file=sys.stderr)
    if not args.log2 and looks_log_scaled(expr):
        print(f"warning: the signals in {args.expression} look log-scaled (all below 32, not whole "
              f"numbers). ViaComplex compares amounts; if these are log2 values, add --log2.",
              file=sys.stderr)
    expr, left_out = adjust_signals(expr, min_signal=args.min_signal, pseudocount=args.pseudocount)
    if left_out:
        print(f"note: {left_out} row(s) with all signals below --min-signal {args.min_signal:g} were "
              f"left out.", file=sys.stderr)
    parts = []
    if args.log2:
        parts.append("log2 input")
    if args.min_signal is not None:
        parts.append(f"min signal {args.min_signal:g} ({left_out} rows left out)")
    if args.pseudocount > 0:
        parts.append(f"pseudocount {args.pseudocount:g}")
    return expr, ", ".join(parts)


def match_versions(args: argparse.Namespace, expr: Expression, ids: list[str]) -> tuple[Expression, list[str]]:
    """Drop Ensembl version suffixes from the expression's gene IDs and from `ids` (the gene-set or
    network IDs), so versioned and unversioned IDs match; a note says how many changed. Off with
    --keep-versions, and in compat mode (v1.0 matched IDs as written)."""
    if args.compat_v1 or args.keep_versions:
        return expr, ids
    genes, n_expr = strip_ensembl_versions(expr.gene_ids)
    ids, n_other = strip_ensembl_versions(list(ids))
    if n_expr or n_other:
        expr = Expression(expr.labels, expr.probe_ids, genes, expr.signals, expr.extra_columns)
        print(f"note: Ensembl IDs are matched without their version suffix ({n_expr} in the expression "
              f"file, {n_other} in the other input); use --keep-versions to match them as written.",
              file=sys.stderr)
    return expr, ids
