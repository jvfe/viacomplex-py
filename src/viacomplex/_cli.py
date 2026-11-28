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
