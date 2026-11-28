#!/usr/bin/env python3
"""Record the instrumented v1.0 oracle's output for every case in fixtures/synthetic/.

    cd modernized/viacomplex/landsub && uv run python src/test/fixtures/freeze_oracle.py

Writes fixtures/oracle/<case>/{points.dat, file_rec.log (only if v1.0 wrote one), console.txt,
COMMAND.txt}. The binary is analysis/viacomplex/oracle/instrumented/bin/viacomplex_instr (build it
with build.sh there). Re-run after adding a case; test_oracle_live.py checks that the frozen files
still equal a fresh run.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]   # repository root (…/viacomplex)
sys.path.insert(0, str(ROOT / "analysis" / "viacomplex" / "oracle" / "instrumented"))
from instr_runner import run_land  # noqa: E402

SYN, OUT = HERE / "synthetic", HERE / "oracle"


def run_case(d: Path):
    meta = json.loads((d / "case.json").read_text())
    net = d / "net.dat" if meta["network"] else None
    return run_land(d / "expr.dat", net, samp=meta["samp"], build=meta["build"], idmode=meta["idmode"])


def main() -> None:
    for d in sorted(p for p in SYN.iterdir() if p.is_dir()):
        r = run_case(d)
        if r.points_text is None:
            sys.exit(f"{d.name}: the oracle wrote no points:\n{r.console[-400:]}")
        o = OUT / d.name
        o.mkdir(parents=True, exist_ok=True)
        (o / "points.dat").write_bytes(r.points_text.encode("latin-1"))
        (o / "console.txt").write_bytes(r.console.encode("latin-1"))
        (o / "COMMAND.txt").write_text(r.command)
        rec = o / "file_rec.log"
        if r.record is None:
            rec.unlink(missing_ok=True)
        else:
            rec.write_bytes(r.record.encode("latin-1"))
        print(f"{d.name}: {r.header} record={'yes' if r.record else 'no'}")


if __name__ == "__main__":
    main()
