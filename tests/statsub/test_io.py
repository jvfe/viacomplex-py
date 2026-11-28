"""viacomplex.io: expression / GFAG readers and bundled GFAG list selection.

Legacy source: statsub.f90:60-198. Default-mode behaviour per MODERNIZATION_BRIEF §7
(Q2g, Q5). Legacy facts confirmed on the 2009 oracle are cited as `oracle:`.
"""

from __future__ import annotations

import numpy as np
import pytest

from .conftest import SAMPLE_EXPR, require_file, shipped
from viacomplex.io import InputFormatError, gfag_file_for, read_expression, read_gfags


def _w(tmp_path, name, text, mode="w"):
    p = tmp_path / name
    if isinstance(text, bytes):
        p.write_bytes(text)
    else:
        p.write_text(text)
    return p


# ----------------------------------------------------------------------------- read_expression
class TestReadExpression:
    def test_rule049_header_fields_3_and_4_become_array_labels(self, tmp_path):
        p = _w(tmp_path, "e.dat", "ID GeneSymbol MCF7_High MCF7_Control\np1 DDR1 721.961 506.543\n")
        expr = read_expression(p)
        assert expr.labels == ("MCF7_High", "MCF7_Control")

    def test_rule049_rule050_four_fields_parsed_into_ids_and_float64_signals(self, tmp_path):
        p = _w(tmp_path, "e.dat",
               "ID Gene A B\n1007_s_at DDR1 721.961 506.543\n1053_at RFC2 50.2213 130.412\n")
        expr = read_expression(p)
        assert expr.probe_ids == ["1007_s_at", "1053_at"]
        assert expr.gene_ids == ["DDR1", "RFC2"]
        assert expr.signals.dtype == np.float64
        assert expr.signals.shape == (2, 2)
        assert expr.signals.tolist() == [[721.961, 506.543], [50.2213, 130.412]]

    def test_rule050_header_line_is_never_data(self, tmp_path):
        # RULE-049: the first line is always discarded as a header even if it looks like data.
        p = _w(tmp_path, "e.dat", "p0 G0 1 2\np1 G1 3 4\n")
        expr = read_expression(p)
        assert expr.probe_ids == ["p1"]
        assert expr.labels == ("1", "2")

    @pytest.mark.parametrize("sep_line", [
        "p1 G1 100 50",
        "p1\tG1\t100\t50",
        "p1,G1,100,50",
        "  p1 ,\t G1 ,, 100   50  ",
    ], ids=["spaces", "tabs", "commas", "mixed-runs"])
    def test_rule050_fields_split_on_runs_of_whitespace_and_commas(self, tmp_path, sep_line):
        # Like Fortran list-directed input (statsub.f90:166). Note: ',,' is a single separator run
        # per the API contract ("split on runs of whitespace/commas").
        p = _w(tmp_path, "e.dat", "ID Gene A B\n" + sep_line + "\n")
        expr = read_expression(p)
        assert (expr.probe_ids, expr.gene_ids, expr.signals.tolist()) == (["p1"], ["G1"], [[100.0, 50.0]])

    def test_rule050_extra_fields_after_the_fourth_are_ignored(self, tmp_path):
        # oracle: fixtures/synthetic/groups line 'p1 G1 100 50 extra' is accepted.
        p = _w(tmp_path, "e.dat", "ID Gene A B\np1 G1 100 50 extra stuff\n")
        expr = read_expression(p)
        assert expr.signals.tolist() == [[100.0, 50.0]]

    def test_rule050_crlf_line_endings_are_accepted(self, tmp_path):
        # The shipped data files use CRLF; oracle matched 394/394 on them.
        p = _w(tmp_path, "e.dat", b"ID Gene A B\r\np1 G1 1 2\r\np2 G2 3 4\r\n")
        expr = read_expression(p)
        assert expr.labels == ("A", "B")
        assert expr.gene_ids == ["G1", "G2"]
        assert expr.signals.tolist() == [[1.0, 2.0], [3.0, 4.0]]

    def test_rule048_last_line_without_newline_is_read(self, tmp_path):
        # oracle: 'enoeol' probe -> 2 probes counted.
        p = _w(tmp_path, "e.dat", "ID Gene A B\np1 G1 1 2\np2 G2 3 4")
        assert len(read_expression(p).probe_ids) == 2

    def test_rule001_q5_gene_ids_are_not_truncated_at_40_chars(self, tmp_path):
        long_id = "smallnucleolarRNAhostgene(non-proteincoding)"  # 44 chars, from expression_a_b.dat
        p = _w(tmp_path, "e.dat", f"ID Gene A B\n238207_at {long_id} 17.8295 10.1005\n")
        assert read_expression(p).gene_ids == [long_id]

    def test_rule034_rule047_q5_slash_is_an_ordinary_character(self, tmp_path):
        # Legacy: warning + "Abort (y/n)?" prompt, then RULE-050 error (oracle confirmed).
        # Q5 fixes RULE-034/047: '/' is part of the field, no prompt, no error.
        p = _w(tmp_path, "e.dat", "ID Gene A/1 B/2\np1 DDR1/DDR2 3 4\n")
        expr = read_expression(p)
        assert expr.labels == ("A/1", "B/2")
        assert expr.gene_ids == ["DDR1/DDR2"]
        assert expr.signals.tolist() == [[3.0, 4.0]]

    def test_rule050_negative_and_zero_signals_are_accepted(self, tmp_path):
        # oracle: '-1' accepted (RULE-050 suspected defect SEC-013 kept: no sign check).
        # 2026-11-28: still the behaviour of nonnegative=False (the compat_v1 path).
        p = _w(tmp_path, "e.dat", "ID Gene A B\np1 G1 -1 0\n")
        assert read_expression(p).signals.tolist() == [[-1.0, 0.0]]

    @pytest.mark.parametrize("body,bad_line", [
        ("p1 G1 1 2\np2 G2 -1 4\np3 G3 5 6\n", 2),
        ("p1 G1 1 2\np2 G2 3 4\np3 G3 5 -0.5\n", 3),
        ("p1 G1 -1e-300 2\n", 1),
    ], ids=["first-signal-mid", "second-signal-last", "tiny-negative"])
    def test_rule050_nonnegative_rejects_negative_signal_with_1_based_data_line(self, tmp_path, body,
                                                                                bad_line):
        # 2026-11-28: negative signals are rejected in default mode (read_expression(nonnegative=True)).
        p = _w(tmp_path, "e.dat", "ID Gene A B\n" + body)
        with pytest.raises(InputFormatError) as ei:
            read_expression(p, nonnegative=True)
        assert ei.value.line == bad_line
        assert f"line {bad_line}" in str(ei.value) and "non-negative" in str(ei.value)

    def test_rule050_nonnegative_allows_zeros(self, tmp_path):
        # 2026-11-28: zeros are allowed; '-0' parses to negative zero, which is zero, not < 0.
        p = _w(tmp_path, "e.dat", "ID Gene A B\np1 G1 0 0\np2 G2 0.0 5\np3 G3 -0 1\n")
        assert read_expression(p, nonnegative=True).signals.tolist() == [[0.0, 0.0], [0.0, 5.0],
                                                                         [0.0, 1.0]]

    def test_rule050_nonnegative_checks_only_the_columns_read(self, tmp_path):
        # 2026-11-28: a negative in an ignored extra column is not a signal (RULE-050/054).
        p = _w(tmp_path, "e.dat", "ID Gene A B\np1 G1 1 2 -9\n")
        assert read_expression(p, nonnegative=True).signals.tolist() == [[1.0, 2.0]]

    def test_rule050_scientific_notation_signals(self, tmp_path):
        p = _w(tmp_path, "e.dat", "ID Gene A B\np1 G1 1.5e2 2E-1\n")
        assert read_expression(p).signals.tolist() == [[150.0, 0.2]]

    @pytest.mark.parametrize("body,bad_line", [
        ("p1 G1 1 2\np2 G2 3\np3 G3 4 5\n", 2),    # oracle: 'line: 2'
        ("p1 G1 1 2\np2 G2 3\n", 2),               # oracle: 'line: 2' (3 fields on last line)
        ("p1 G1 1 2\np2 G2 abc 5\n", 2),           # oracle: 'line: 2' (non-numeric)
        ("p1 G1 1 2\np2 G2 5 xyz\n", 2),
        ("p1 G1 1 2\np2 G2 3 4\np3 G3\n", 3),
        ("p1\n", 1),
        ("p1 G1 1 2\np2 G2 1e999 1\n", 2),       # overflows to inf: not a finite signal
        ("p1 G1 -1e400 2\n", 1),
        ("p1 G1 nan 2\n", 1),
    ], ids=["3-fields-mid", "3-fields-last", "nonnumeric-a", "nonnumeric-b", "2-fields", "1-field",
            "overflow-inf", "overflow-neg-inf", "nan"])
    def test_rule050_bad_data_line_raises_with_1_based_data_line_number(self, tmp_path, body, bad_line):
        p = _w(tmp_path, "e.dat", "ID Gene A B\n" + body)
        with pytest.raises(InputFormatError) as ei:
            read_expression(p)
        assert ei.value.line == bad_line
        assert str(ei.value)  # carries a message

    def test_rule050_blank_data_line_is_an_error(self, tmp_path):
        # oracle: a blank line between data lines aborts (legacy reports the FOLLOWING line
        # number, 3, an artefact of list-directed reads); the line number is not pinned here.
        p = _w(tmp_path, "e.dat", "ID Gene A B\np1 G1 1 2\n\np2 G2 3 4\n")
        with pytest.raises(InputFormatError):
            read_expression(p)

    def test_rule050_one_sample_three_column_file_fails_on_line_1(self, tmp_path):
        p = _w(tmp_path, "e.dat", "ID Gene A\np1 G1 1\np2 G2 2\n")
        with pytest.raises(InputFormatError) as ei:
            read_expression(p)
        assert ei.value.line == 1

    def test_rule048_header_only_file_raises(self, tmp_path):
        # oracle: 'Error in "functional data" file format', nothing written.
        p = _w(tmp_path, "e.dat", "ID Gene A B\n")
        with pytest.raises(InputFormatError):
            read_expression(p)

    def test_rule048_completely_empty_file_raises_cleanly(self, tmp_path):
        # Legacy crashes the session (SEC-014); the rewrite must raise InputFormatError instead.
        p = _w(tmp_path, "e.dat", "")
        with pytest.raises(InputFormatError):
            read_expression(p)

    def test_rule050_sample_dataset_reads_all_54613_probes(self):
        expr = read_expression(require_file(SAMPLE_EXPR))
        assert expr.labels == ("MCF7_High", "MCF7_Control")
        assert len(expr.probe_ids) == len(expr.gene_ids) == 54613  # BASELINE footer
        assert expr.signals.shape == (54613, 2)
        assert expr.probe_ids[0] == "1007_s_at" and expr.gene_ids[0] == "DDR1"
        assert expr.signals[0].tolist() == [721.961, 506.543]
        assert (expr.probe_ids[-1], expr.gene_ids[-1]) == ("91952_at", "LOC90379")
        assert expr.signals[-1].tolist() == [27.6007, 56.3846]


# ----------------------------------------------------------------------------- read_gfags
class TestReadGfags:
    def test_rule051_rows_are_group_gene_pairs_after_header(self, tmp_path):
        p = _w(tmp_path, "g.dat", "GFAGs Gene_Symbol\nApoptosis AIFM1\nApoptosis AKT1\nCancer_mutation TP53\n")
        assert read_gfags(p) == [("Apoptosis", "AIFM1"), ("Apoptosis", "AKT1"), ("Cancer_mutation", "TP53")]

    def test_rule051_extra_tokens_ignored_and_tabs_commas_crlf_accepted(self, tmp_path):
        p = _w(tmp_path, "g.dat", b"G Gene\r\nA\tG1\textra\r\nB,G2\r\n")
        assert read_gfags(p) == [("A", "G1"), ("B", "G2")]

    def test_rule053_duplicate_rows_are_kept(self, tmp_path):
        # The reader keeps every row; 2026-11-28 (RULE-053 count once) the default-mode dedup and
        # its report happen in analyze() (StatResult.duplicates), see test_stats_observed.py.
        p = _w(tmp_path, "g.dat", "G Gene\nA G1\nA G1\n")
        assert read_gfags(p) == [("A", "G1"), ("A", "G1")]

    def test_rule048_blank_lines_in_gfag_list_are_skipped(self, tmp_path):
        # oracle: 'gfblank' probe -> 2 genes in all GFAGs; list-directed counting skips blanks.
        p = _w(tmp_path, "g.dat", "G Gene\nA G1\n\nA G2\n")
        assert read_gfags(p) == [("A", "G1"), ("A", "G2")]

    def test_rule051_one_token_line_raises_with_line_number(self, tmp_path):
        # Legacy: 'Error reading "gfags data" file' (oracle, no line number). Default: line number.
        p = _w(tmp_path, "g.dat", "G Gene\nA G1\nB\nA G2\n")
        with pytest.raises(InputFormatError) as ei:
            read_gfags(p)
        assert ei.value.line == 2

    def test_rule048_header_only_gfag_file_raises(self, tmp_path):
        # oracle: 'Error in "gfags data" file format'.
        p = _w(tmp_path, "g.dat", "Group Gene\n")
        with pytest.raises(InputFormatError):
            read_gfags(p)

    def test_rule052_group_names_and_genes_not_truncated(self, tmp_path):
        g = "VeryLongGroupNameThatExceedsFortyCharacters_X"
        gene = "ABCDEFGHIJABCDEFGHIJABCDEFGHIJABCDEFGHIJ_one"
        p = _w(tmp_path, "g.dat", f"G Gene\n{g} {gene}\n")
        assert read_gfags(p) == [(g, gene)]

    def test_rule052_shipped_symbol_list_has_394_rows_and_10_groups(self):
        rows = read_gfags(gfag_file_for("symbol"))
        assert len(rows) == 394  # BASELINE: 'No. of genes in all GFAGs: 394' (last line has no EOL)
        assert rows[0] == ("Apoptosis", "AIFM1")
        groups = list(dict.fromkeys(g for g, _ in rows))
        counts = {g: sum(1 for x, _ in rows if x == g) for g in groups}
        assert counts == {
            "Apoptosis": 86, "Transcriptional_activity": 80, "Cell_lethality": 39,
            "Chromosome_stability": 38, "Cancer_mutation": 35, "Genetic_plasticity": 31,
            "Nucleotide_excision_repair": 27, "Mismatch_repair": 24, "Recombinational_repair": 19,
            "Base_excision_repair": 15,
        }


# ----------------------------------------------------------------------------- gfag_file_for
class TestGfagFileFor:
    @pytest.mark.parametrize("idmode,fname", [
        ("symbol", "gfag_symbol.ini"),
        ("unigene", "gfag_unigene.ini"),
        ("uniprot", "gfag_uniprot.ini"),
        ("refseq", "gfag_refseq.ini"),
        ("entrez", "gfag_entrez.ini"),
        ("emblpeptide", "gfag_emblpep.ini"),   # Q2g: legacy fell back to gfag_symbol.ini (RULE-046)
        ("emblgene", "gfag_emblgene.ini"),     # Q2g
    ])
    def test_rule046_rule044_idmode_maps_to_bundled_list(self, idmode, fname):
        path = gfag_file_for(idmode)
        assert path.name == fname
        assert path.parent.name == "data" and path.parent.parent.name == "viacomplex"
        assert path.is_file()
        # Bundled copy is byte-identical to the list shipped with v1.0.
        assert path.read_bytes() == shipped(fname).read_bytes()

    @pytest.mark.parametrize("bad", ["emblp", "emblg", "Symbol", "SYMBOL", "", "gene", "symbol "])
    def test_rule046_q2g_unknown_idmode_is_an_error_not_a_symbol_fallback(self, bad):
        # Legacy: unknown key -> gfag_symbol.ini silently. RULE-044: names are case-sensitive.
        with pytest.raises(ValueError):
            gfag_file_for(bad)


# ----------------------------------------------------------------------------- one-sample mode
class TestOneSampleRead:
    """RULE-054: one-sample `land` reads probe, gene and one signal; further columns are ignored."""

    def test_rule054_three_column_file(self, tmp_path):
        p = _w(tmp_path, "e.dat", "ID Gene A\np1 G1 1.5\np2 G2 2\n")
        expr = read_expression(p, samples=1)
        assert expr.signals.shape == (2, 1) and expr.signals[:, 0].tolist() == [1.5, 2.0]
        assert expr.labels == ("A", "")

    def test_rule054_extra_columns_ignored(self, tmp_path):
        p = _w(tmp_path, "e.dat", "ID Gene A B\np1 G1 1 junk\n")
        assert read_expression(p, samples=1).signals.tolist() == [[1.0]]

    def test_rule054_two_field_line_raises_with_line_number(self, tmp_path):
        p = _w(tmp_path, "e.dat", "ID Gene A\np1 G1 1\np2 G2\n")
        with pytest.raises(InputFormatError) as ei:
            read_expression(p, samples=1)
        assert ei.value.line == 2

    def test_samples_must_be_1_or_2(self, tmp_path):
        p = _w(tmp_path, "e.dat", "ID Gene A B\np1 G1 1 2\n")
        with pytest.raises(ValueError):
            read_expression(p, samples=3)


# ------------------------------------------------------------------ SEC-012 (2026-11-28): ';' in names
@pytest.mark.parametrize("gfag,line", [("G Gene\nA;B G1\n", 1), ("G Gene\nA G1\nB G;2\n", 2)])
def test_sec012_semicolon_in_gfag_names_or_genes_is_rejected_with_line(tmp_path, gfag, line):
    with pytest.raises(InputFormatError) as ei:
        read_gfags(_w(tmp_path, "g.dat", gfag))
    assert ei.value.line == line and "separator" in str(ei.value)


def test_sec012_semicolon_in_gene_id_or_label_is_rejected(tmp_path):
    with pytest.raises(InputFormatError) as ei:
        read_expression(_w(tmp_path, "e.dat", "ID Gene A B\np1 G1 1 2\np2 G;2 3 4\n"))
    assert ei.value.line == 2
    with pytest.raises(InputFormatError):
        read_expression(_w(tmp_path, "e2.dat", "ID Gene A;x B\np1 G1 1 2\n"))


# ------------------------------------------------------------------ v2 security pass (2026-11-28)
@pytest.mark.parametrize("name", ['"=HYPERLINK(""x"")"', 'a"b'])
def test_v2_001_double_quote_in_names_is_rejected(tmp_path, name):
    with pytest.raises(InputFormatError) as ei:
        read_gfags(_w(tmp_path, "g.dat", f"G Gene\n{name} G1\n"))
    assert ei.value.line == 1 and "text quote" in str(ei.value)
    with pytest.raises(InputFormatError):
        read_expression(_w(tmp_path, "e.dat", f"ID Gene {name} B\np1 G1 1 2\n"))


@pytest.mark.parametrize("name", ["\x1b[2JOK", "a\x07b", "x\x9by", "d\x7f"])
def test_v2_004_control_characters_in_names_are_rejected(tmp_path, name):
    with pytest.raises(InputFormatError) as ei:
        read_gfags(_w(tmp_path, "g.dat", f"G Gene\nG1 {name}\n"))
    assert "control characters" in str(ei.value)
    with pytest.raises(InputFormatError):
        read_expression(_w(tmp_path, "e.dat", f"ID Gene A B\n{name} G1 1 2\n"))


def test_v2_003_number_parser_is_linear_on_a_long_bad_token():
    import time
    from viacomplex.io import parse_real
    t = time.perf_counter()
    with pytest.raises(ValueError):
        parse_real("1" * 200_000 + "x")      # the old pattern took minutes here
    assert time.perf_counter() - t < 1.0
    for ok in ("1", "1.", ".5", "1.5", "-2.5e3", "3D-2", "+7"):
        parse_real(ok)
    for bad in ("1..2", ".", "e5", "1e", "nan", "inf", "1_0"):
        with pytest.raises(ValueError):
            parse_real(bad)


def test_v2_010_error_messages_cut_long_tokens(tmp_path):
    with pytest.raises(InputFormatError) as ei:
        read_expression(_w(tmp_path, "e.dat", "ID Gene A B\np1 G1 " + "1" * 5000 + "x 2\n"))
    assert len(str(ei.value)) < 200 and "characters" in str(ei.value)
