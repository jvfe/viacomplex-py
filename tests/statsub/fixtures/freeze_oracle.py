"""Re-freeze the recorded oracle outputs for the synthetic fixtures.

Run from the project root (modernized/viacomplex/statsub):

    uv run python src/test/fixtures/freeze_oracle.py

For each directory in fixtures/synthetic/<name>/ (expr.dat + gfags.dat) it runs
the 2009 binary RUNS times with idmode symbol, nboot NBOOT, fdrcut 0.05, and
writes fixtures/oracle/<name>/run<k>.csv (byte-exact legacy output, latin-1)
plus fixtures/oracle/<name>/COMMAND.txt (the exact stdin piped to the binary).
The command template is documented in oracle_runner.py.
"""

from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

from oracle_runner import LEGACY_ENCODING, oracle_bin, run_oracle_raw  # noqa: E402

RUNS = 5
NBOOT = 5000
FDRCUT = 0.05


def main() -> int:
    for case in sorted((HERE / "synthetic").iterdir()):
        out_dir = HERE / "oracle" / case.name
        out_dir.mkdir(parents=True, exist_ok=True)
        command = None
        for k in range(1, RUNS + 1):
            run = run_oracle_raw(case / "expr.dat", case / "gfags.dat",
                                 idmode="symbol", nboot=NBOOT, fdrcut=FDRCUT)
            if run.csv_text is None:
                raise SystemExit(f"{case.name}: oracle wrote nothing\n{run.console}")
            (out_dir / f"run{k}.csv").write_bytes(run.csv_text.encode(LEGACY_ENCODING))
            command = run.command
        (out_dir / "COMMAND.txt").write_text(
            f"# binary: {oracle_bin() / 'viacomplex.exe'} (LD_LIBRARY_PATH={oracle_bin()})\n"
            f"# workdir: fresh tmp dir with the bin dir's *.ini files, "
            f"{case.name}/expr.dat -> expr.dat, {case.name}/gfags.dat -> gfags.dat\n"
            f"# runs: {RUNS}\n# stdin:\n" + command
        )
        print(f"froze {case.name}: {RUNS} runs")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
