"""stat and land with --exp/--ctr/--gene-col, --log2, --min-signal and --pseudocount (new in v2).
The reader is tested in tests/statsub/test_expression_columns.py; here, the commands."""

from __future__ import annotations

import numpy as np
import pytest

import viacomplex.land_cli
from viacomplex.main import main
from viacomplex.render import Caption, caption_text

NET = "*edges\nTP53\tBRCA1\nBRCA1\tXPC\nXPC\tATM\nATM\tTP53\n*nodes\nTP53\t0.1\t0.1\nBRCA1\t0.3\t0.8\nXPC\t0.7\t0.5\nATM\t0.9\t0.2\n"


@pytest.fixture
def data(tmp_path):
    """A gene x samples matrix (two replicates per condition), the same data averaged by hand in
    v1.0's layout, and a gene-set list."""
    rng = np.random.default_rng(7)
    genes = [f"G{i}" for i in range(60)] + ["TP53", "BRCA1", "XPC", "ATM"]
    counts = rng.integers(0, 500, (len(genes), 4))
    matrix = ["gene_id\tctrl_1\tctrl_2\ttrt_1\ttrt_2"]
    v1 = ["ID Gene Treated Control"]
    for g, (c1, c2, t1, t2) in zip(genes, counts):
        matrix.append(f"{g}\t{c1}\t{c2}\t{t1}\t{t2}")
        v1.append(f"{g} {g} {float(t1 + t2) / 2!r} {float(c1 + c2) / 2!r}")
    (tmp_path / "counts.tsv").write_text("\n".join(matrix) + "\n")
    (tmp_path / "v1.dat").write_text("\n".join(v1) + "\n")
    gfags = ["GFAGs Gene"] + [f"S{i % 4} {g}" for i, g in enumerate(genes)]
    (tmp_path / "sets.dat").write_text("\n".join(gfags) + "\n")
    (tmp_path / "net.dat").write_text(NET)
    return tmp_path


def report_body(path):
    return [l for l in path.read_text(encoding="latin-1").splitlines() if not l.startswith("Array_")]


RNASEQ = ["--exp", "trt_1,trt_2", "--ctr", "ctrl_1,ctrl_2"]


class TestStat:
    def test_named_columns_equal_the_hand_averaged_v1_file(self, data):
        assert main(["stat", "counts.tsv", "sets.dat", *RNASEQ, "--seed", "3", "--statfile", "a.csv"]) == 0
        assert main(["stat", "v1.dat", "sets.dat", "--seed", "3", "--statfile", "b.csv"]) == 0
        assert report_body(data / "a.csv") == report_body(data / "b.csv")
        assert "Array_1 (Exp.):;trt_1+trt_2" in (data / "a.csv").read_text(encoding="latin-1")
        assert "Signals:" not in (data / "a.csv").read_text(encoding="latin-1")

    def test_matrix_in_v1_layout_warns_about_ignored_columns(self, data, capsys):
        assert main(["stat", "counts.tsv", "sets.dat", "--seed", "3"]) == 0
        err = capsys.readouterr().err
        assert "has 5 columns, but only the first four are read" in err and "ignored: trt_2" in err
        assert "--exp and --ctr" in err

    def test_log2_equals_the_linear_file(self, data, capsys):
        rows = (data / "v1.dat").read_text().splitlines()
        logged = [rows[0]] + [" ".join(f[:2] + [repr(float(np.log2(float(v) + 1))) for v in f[2:]])
                              for f in (r.split() for r in rows[1:])]
        (data / "log.dat").write_text("\n".join(logged) + "\n")
        assert main(["stat", "log.dat", "sets.dat", "--seed", "3", "--statfile", "warned.csv"]) == 0
        assert "look log-scaled" in capsys.readouterr().err
        assert main(["stat", "log.dat", "sets.dat", "--seed", "3", "--log2", "--statfile", "a.csv"]) == 0
        assert "log-scaled" not in capsys.readouterr().err
        assert main(["stat", "v1.dat", "sets.dat", "--seed", "3", "--pseudocount", "1", "--statfile", "b.csv"]) == 0
        a, b = report_body(data / "a.csv"), report_body(data / "b.csv")
        assert "Signals:;log2 input" in a and "Signals:;pseudocount 1" in b
        same = lambda lines: [l for l in lines if not l.startswith("Signals:")]
        assert same(a) == same(b)   # 2^log2(x+1) = x + 1, up to float rounding of the printed values

    def test_min_signal_and_pseudocount_are_recorded(self, data, capsys):
        means = [tuple(map(float, r.split()[2:])) for r in (data / "v1.dat").read_text().splitlines()[1:]]
        below = sum(max(m) < 250 for m in means)
        assert 0 < below < len(means)
        assert main(["stat", "counts.tsv", "sets.dat", *RNASEQ, "--min-signal", "250", "--pseudocount", "1",
                     "--seed", "3"]) == 0
        assert f"note: {below} row(s) with all signals below --min-signal 250 were left out" in capsys.readouterr().err
        text = (data / "stat.csv").read_text(encoding="latin-1")
        assert f"Signals:;min signal 250 ({below} rows left out), pseudocount 1" in text.splitlines()

    def test_default_run_has_no_signals_line_and_no_new_warnings(self, data, capsys):
        assert main(["stat", "v1.dat", "sets.dat", "--seed", "3"]) == 0
        assert "Signals:" not in (data / "stat.csv").read_text(encoding="latin-1")
        err = capsys.readouterr().err
        assert "columns" not in err and "log-scaled" not in err


class TestLand:
    def spy(self, monkeypatch):
        seen = []
        real = viacomplex.land_cli.draw

        def draw(landscape, path, caption, **kw):
            seen.append(caption)
            return real(landscape, path, caption, **kw)

        monkeypatch.setattr(viacomplex.land_cli, "draw", draw)
        return seen

    def test_two_sample_named_columns(self, data, monkeypatch):
        seen = self.spy(monkeypatch)
        assert main(["land", "counts.tsv", "net.dat", "--samp", "2", *RNASEQ, "--pseudocount", "1",
                     "--points", "p.csv", "--landfile", "a.pdf"]) == 0
        assert seen[0].signals == "pseudocount 1"
        assert main(["land", "v1.dat", "net.dat", "--samp", "2", "--pseudocount", "1",
                     "--points", "q.csv", "--landfile", "b.pdf"]) == 0
        assert (data / "p.csv").read_text(encoding="latin-1") == (data / "q.csv").read_text(encoding="latin-1")

    def test_one_sample_takes_exp_only(self, data, monkeypatch):
        seen = self.spy(monkeypatch)
        assert main(["land", "counts.tsv", "net.dat", "--exp", "trt_1,trt_2", "--landfile", "a.pdf"]) == 0
        assert seen[0].signals == ""

    def test_caption_names_the_signal_preparation(self):
        text = caption_text(Caption(overlap=False, builtin_model=False, signals="log2 input, pseudocount 1"))
        assert 'signals "log2 input, pseudocount 1", ' in text
        assert "signals" not in caption_text(Caption(overlap=False, builtin_model=False))


class TestUsage:
    @pytest.mark.parametrize("argv, message", [
        (["stat", "counts.tsv", "--exp", "trt_1"], "--exp needs --ctr"),
        (["stat", "counts.tsv", "--ctr", "ctrl_1"], "--ctr and --gene-col need --exp"),
        (["stat", "counts.tsv", "--gene-col", "gene_id"], "--ctr and --gene-col need --exp"),
        (["land", "counts.tsv", "--exp", "trt_1", "--ctr", "ctrl_1"], "--ctr needs --samp 2"),
        (["stat", "counts.tsv", "--compat-v1", "--log2"], "--compat-v1 reads v1.0's layout"),
        (["land", "counts.tsv", "--compat-v1", "--pseudocount", "1"], "--compat-v1 reads v1.0's layout"),
        (["stat", "counts.tsv", "--pseudocount", "-1"], "must be a non-negative number"),
        (["stat", "counts.tsv", "--min-signal", "inf"], "must be a non-negative number"),
        (["stat", "counts.tsv", "--min-signal", "nan"], "must be a non-negative number"),
        (["stat", "counts.tsv", "--exp", "a,,b", "--ctr", "c"], "comma-separated column names"),
    ])
    def test_exit_2_and_nothing_written(self, data, capsys, argv, message):
        assert main(argv) == 2
        assert message in capsys.readouterr().err
        assert not (data / "stat.csv").exists() and not (data / "plot.pdf").exists()

    def test_unknown_column_is_an_input_error(self, data, capsys):
        assert main(["stat", "counts.tsv", "--exp", "trt_x", "--ctr", "ctrl_1"]) == 1
        assert "no column named 'trt_x'" in capsys.readouterr().err

    @pytest.mark.parametrize("command", ["stat", "land"])
    def test_help_lists_the_options(self, command, capsys):
        assert main([command, "--help"]) == 0
        out = capsys.readouterr().out
        for option in ("--exp COLS", "--ctr COLS", "--gene-col NAME", "--log2", "--min-signal S",
                       "--pseudocount C"):
            assert option in out
