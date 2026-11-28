"""overlap_points against the three recorded v1.0 baselines (analysis/viacomplex/BASELINE.md, Phase 2).

analysis/viacomplex/oracle/baseline/land/landtop_{gm,medusa,pajek}/points.dat hold exactly what v1.0
landtop handed to landdata_top: `# landdata_top n=<N>`, then x, y, TO (ES16.8E2, 32-bit REAL).
Same count, same order, rel 1e-6. A missing baseline FAILS the test.
  RULE-025/028/029 (computation), RULE-058/060 (landtop reads Pajek), RULE-059 (Medusa)
"""

from __future__ import annotations

import pytest

from .conftest import require_file, shipped
from .helpers import assert_points_match, header_count, parse_points_dat, rows_of
from viacomplex.land import load_builtin_model
from viacomplex.network import read_network
from viacomplex.topology import overlap_points

CASES = {
    # baseline dir: (network loader, COMMAND.txt first line)
    "landtop_gm": (lambda: load_builtin_model("symbol")[0], "landtop gmmodel"),
    "landtop_medusa": (lambda: read_network(shipped("stab_network.dat")), "landtop net.dat"),
    "landtop_pajek": (lambda: read_network(shipped("stab_network.net")), "landtop net.net"),
}


def baseline(baseline_dir, name):
    d = baseline_dir / name
    text = require_file(d / "points.dat").read_bytes().decode("latin-1")
    command = require_file(d / "COMMAND.txt").read_text().splitlines()[0]
    return parse_points_dat(text), command


@pytest.mark.parametrize("name", list(CASES))
def test_rule025_rule028_rule029_overlap_points_equal_recorded_baseline(name, baseline_dir, equivalence):
    loader, command = CASES[name]
    (header, rows), recorded_command = baseline(baseline_dir, name)
    assert recorded_command == command
    assert header_count(header) == len(rows) == 9150
    assert_points_match(rows_of(overlap_points(loader(), compat_v1=True)), rows, label=name)
    equivalence.record()


def test_rule058_rule060_v1_landtop_read_the_shipped_pajek_file(baseline_dir, equivalence):
    # unlike v1.0 land (RULE-057), v1.0 landtop parsed stab_network.net as Pajek
    d = baseline_dir / "landtop_pajek"
    console = require_file(d / "console.txt").read_bytes().decode("latin-1")
    assert "Running..." in console and "Inconsistent network format" not in console
    equivalence.record()


@pytest.mark.parametrize("name", list(CASES))
def test_rule029_baseline_lists_each_unordered_pair_twice_like_overlap_points(name, baseline_dir, equivalence, compat_v1=True):
    (_, rows), _ = baseline(baseline_dir, name)
    op = overlap_points(CASES[name][0](), compat_v1=True)
    # every (i, j) has a mirror (j, i) carrying the same oracle row
    index = {tuple(p): k for k, p in enumerate(op.pairs.tolist())}
    assert len(index) == len(rows)
    for (i, j), k in index.items():
        assert rows[index[(j, i)]] == pytest.approx(rows[k], rel=1e-7)
    equivalence.record()
