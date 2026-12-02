"""Expression input beyond v1.0's layout (new in v2): columns chosen by header name with replicates
averaged, log2 input, the log-scale check, and the optional minimum-signal filter and pseudocount.
With none of them a file is read exactly as before (the recorded v1.0 baselines cover that)."""

from __future__ import annotations

import numpy as np
import pytest

from viacomplex.io import (Columns, InputFormatError, adjust_signals, looks_log_scaled,
                           read_expression)

MATRIX = ("gene_id\tctrl_1\tctrl_2\ttrt_1\ttrt_2\n"
          "TP53\t120\t130\t300\t310\n"
          "BRCA1\t50\t54\t20\t22\n"
          "ATM\t0\t0\t3\t1\n")
RNASEQ = Columns(exp=("trt_1", "trt_2"), ctr=("ctrl_1", "ctrl_2"))


def write(tmp_path, text, name="e.tsv"):
    p = tmp_path / name
    p.write_text(text)
    return p


class TestNamedColumns:
    def test_gene_matrix_replicates_are_averaged(self, tmp_path):
        e = read_expression(write(tmp_path, MATRIX), columns=RNASEQ)
        assert e.gene_ids == ["TP53", "BRCA1", "ATM"]
        assert e.probe_ids == e.gene_ids          # no probe column: one row per gene
        assert e.labels == ("trt_1+trt_2", "ctrl_1+ctrl_2")
        assert np.array_equal(e.signals, [[305, 125], [21, 52], [2, 0]])

    def test_single_columns_and_one_sample(self, tmp_path):
        p = write(tmp_path, MATRIX)
        two = read_expression(p, columns=Columns(exp=("trt_2",), ctr=("ctrl_1",)))
        assert np.array_equal(two.signals[:, 0], [310, 22, 1]) and np.array_equal(two.signals[:, 1], [120, 50, 0])
        one = read_expression(p, samples=1, columns=Columns(exp=("trt_1", "trt_2")))
        assert one.signals.shape == (3, 1) and one.labels == ("trt_1+trt_2", "")

    def test_a_v1_file_read_by_name_matches_the_v1_reading(self, tmp_path):
        v1 = "ID Gene High Control\np1 TP53 721.9 506.5\np2 TP53 100 50\np3 ATM 3 4\n"
        p = write(tmp_path, v1)
        old = read_expression(p)
        new = read_expression(p, columns=Columns(exp=("High",), ctr=("Control",), gene="Gene"))
        assert new.gene_ids == old.gene_ids and np.array_equal(new.signals, old.signals)
        assert new.labels == old.labels

    @pytest.mark.parametrize("text", [
        # R write.csv: quoted, empty name above the row names
        '"","ctrl_1","ctrl_2","trt_1","trt_2"\n"TP53",120,130,300,310\n"BRCA1",50,54,20,22\n"ATM",0,0,3,1\n',
        # R write.table(sep="\t") and pandas to_csv: no name above the row names
        "ctrl_1\tctrl_2\ttrt_1\ttrt_2\nTP53\t120\t130\t300\t310\nBRCA1\t50\t54\t20\t22\nATM\t0\t0\t3\t1\n",
        ",ctrl_1,ctrl_2,trt_1,trt_2\nTP53,120,130,300,310\nBRCA1,50,54,20,22\nATM,0,0,3,1\n",
    ], ids=["r-write-csv", "r-write-table", "pandas"])
    def test_r_and_pandas_exports(self, tmp_path, text):
        e = read_expression(write(tmp_path, text), columns=RNASEQ)
        assert e.gene_ids == ["TP53", "BRCA1", "ATM"]
        assert np.array_equal(e.signals, [[305, 125], [21, 52], [2, 0]])

    def test_gene_column_by_name(self, tmp_path):
        text = "ens\tsymbol\ta\tb\nENSG1\tTP53\t1\t2\n"
        e = read_expression(write(tmp_path, text), columns=Columns(exp=("a",), ctr=("b",), gene="symbol"))
        assert e.gene_ids == ["TP53"]

    @pytest.mark.parametrize("columns, message", [
        (Columns(exp=("trt_x",), ctr=("ctrl_1",)), r"--exp: no column named 'trt_x'.*columns: gene_id, ctrl_1"),
        (Columns(exp=("trt_1",), ctr=("ctrl_1",), gene="nope"), "--gene-col: no column named 'nope'"),
        (Columns(exp=("trt_1", "trt_1"), ctr=("ctrl_1",)), "--exp names a column twice"),
        (Columns(exp=("gene_id",), ctr=("ctrl_1",)), "--exp: column 'gene_id' is the gene column"),
        (Columns(exp=("trt_1",), ctr=("trt_1",)), "column 'trt_1' is in both --exp and --ctr"),
    ])
    def test_column_errors(self, tmp_path, columns, message):
        with pytest.raises(InputFormatError, match=message):
            read_expression(write(tmp_path, MATRIX), columns=columns)

    def test_duplicate_header_name_is_ambiguous(self, tmp_path):
        with pytest.raises(InputFormatError, match="2 columns are named 'a'"):
            read_expression(write(tmp_path, "g a a b\nX 1 2 3\n"), columns=Columns(exp=("a",), ctr=("b",)))

    @pytest.mark.parametrize("row, message", [
        ("TP53\t120\t130\t300", "line 1: expected 5 fields as in the header, found 4"),
        ("TP53\t120\t130\t300\tNA", "line 1: signal values must be numbers: '300 NA'"),
        ('""\t1\t2\t3\t4', "line 1: empty gene ID"),
        ("TP53\t120\t-1\t300\t310", "line 1: signals must be non-negative.*--log2"),
    ])
    def test_row_errors(self, tmp_path, row, message):
        with pytest.raises(InputFormatError, match=message):
            read_expression(write(tmp_path, MATRIX.splitlines()[0] + "\n" + row + "\n"), columns=RNASEQ,
                            nonnegative=True)


class TestLog2:
    def test_v1_layout(self, tmp_path):
        e = read_expression(write(tmp_path, "ID Gene A B\np1 TP53 3 -1\n"), log2=True, nonnegative=True)
        assert np.array_equal(e.signals, [[8.0, 0.5]])

    def test_replicates_are_averaged_as_amounts(self, tmp_path):
        text = "g a1 a2 b\nTP53 1 3 0\n"
        e = read_expression(write(tmp_path, text), columns=Columns(exp=("a1", "a2"), ctr=("b",)), log2=True)
        assert np.array_equal(e.signals, [[5.0, 1.0]])   # (2 + 8) / 2, not 2^((1+3)/2) = 4

    def test_value_too_large_for_log2(self, tmp_path):
        with pytest.raises(InputFormatError, match=r"line 1: --log2: 721.9 cannot be a log2 value.*already linear"):
            read_expression(write(tmp_path, "ID Gene A B\np1 TP53 721.9 506\n"), log2=True)

    def test_negative_signal_message_points_to_log2(self, tmp_path):
        with pytest.raises(InputFormatError, match="for log2 values use --log2"):
            read_expression(write(tmp_path, "ID Gene A B\np1 TP53 -0.5 2\n"), nonnegative=True)


class TestV1LayoutExtras:
    def test_extra_columns_are_reported(self, tmp_path):
        e = read_expression(write(tmp_path, MATRIX))
        assert e.extra_columns == ("trt_2",)

    def test_four_columns_have_none(self, tmp_path):
        assert read_expression(write(tmp_path, "ID Gene A B\np1 TP53 1 2\n")).extra_columns == ()

    def test_too_few_fields_suggests_named_columns(self, tmp_path):
        with pytest.raises(InputFormatError, match="use --exp and --ctr"):
            read_expression(write(tmp_path, "gene ctrl trt\nTP53 1 2\n"))


class TestLooksLogScaled:
    def make(self, tmp_path, values):
        rows = "".join(f"p{i} G{i} {a} {b}\n" for i, (a, b) in enumerate(values))
        return read_expression(write(tmp_path, "ID Gene A B\n" + rows))

    def test_log2_intensities(self, tmp_path):
        rng = np.random.default_rng(1)
        assert looks_log_scaled(self.make(tmp_path, rng.uniform(2, 14, (200, 2)).round(3)))

    def test_linear_intensities(self, tmp_path):
        rng = np.random.default_rng(1)
        assert not looks_log_scaled(self.make(tmp_path, 2 ** rng.uniform(2, 14, (200, 2)).round(3)))

    def test_small_counts_are_whole_numbers(self, tmp_path):
        rng = np.random.default_rng(1)
        assert not looks_log_scaled(self.make(tmp_path, rng.integers(0, 30, (200, 2))))

    def test_too_few_rows_to_tell(self, tmp_path):
        assert not looks_log_scaled(self.make(tmp_path, [(2.5, 3.5)] * 49))


class TestAdjustSignals:
    def expr(self, tmp_path):
        return read_expression(write(tmp_path, MATRIX), columns=RNASEQ)

    def test_defaults_change_nothing(self, tmp_path):
        e = self.expr(tmp_path)
        same, left_out = adjust_signals(e)
        assert left_out == 0 and np.array_equal(same.signals, e.signals) and same.gene_ids == e.gene_ids

    def test_min_signal_leaves_out_rows_with_all_signals_below(self, tmp_path):
        e, left_out = adjust_signals(self.expr(tmp_path), min_signal=21)
        assert left_out == 1 and e.gene_ids == ["TP53", "BRCA1"]   # BRCA1 kept: control 52 >= 21
        assert e.probe_ids == e.gene_ids

    def test_pseudocount_is_added_to_every_signal(self, tmp_path):
        e, _ = adjust_signals(self.expr(tmp_path), pseudocount=1)
        assert np.array_equal(e.signals, [[306, 126], [22, 53], [3, 1]])

    def test_filter_before_pseudocount(self, tmp_path):
        e, left_out = adjust_signals(self.expr(tmp_path), min_signal=2.5, pseudocount=1)
        assert left_out == 1 and e.gene_ids == ["TP53", "BRCA1"]   # ATM (2, 0) is below 2.5 before the +1

    def test_everything_below_is_an_error(self, tmp_path):
        with pytest.raises(InputFormatError, match="every row has all its signals below --min-signal 1000"):
            adjust_signals(self.expr(tmp_path), min_signal=1000)
