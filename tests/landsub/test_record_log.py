"""viacomplex.land.write_record_log: file_rec.log content (RULE-068).

Legacy: landsub.f90:581-602. v1.0 wrote, only when nodes were missing:
  ' ViaComplex v.1.0 (BETA)' / 'This is a record file' / '... nof found ...' / dashes /
  '<idmode>(s) not found:' (built-in) or 'Node(s) not found:' (user network) /
  one '(I7,4X,A20)' line per ID (cut to 20 characters) / dashes / 'Data analysis plottet at:<landfile>'.
New: full IDs, typos may be fixed, content pinned (not bytes). Overwrites an existing file.
"""

from __future__ import annotations

import pytest

from .helpers import parse_record_ids, read_text, record_heading
from viacomplex.land import write_record_log


def test_rule068_builtin_model_heading_names_the_idmode(tmp_path):
    p = tmp_path / "file_rec.log"
    write_record_log(p, ("AIFM1", "AKT1"), idmode="symbol", landfile="plot.pdf")
    text = read_text(p)
    assert "ViaComplex" in text
    assert record_heading(text) == "symbol(s) not found:"
    assert parse_record_ids(text) == ["AIFM1", "AKT1"]
    assert "plot.pdf" in text


@pytest.mark.parametrize("idmode", ["entrez", "uniprot", "emblpeptide"])
def test_rule068_heading_for_other_idmodes(tmp_path, idmode):
    p = tmp_path / "file_rec.log"
    write_record_log(p, ("X1",), idmode=idmode, landfile="plot.pdf")
    assert record_heading(read_text(p)) == f"{idmode}(s) not found:"


def test_rule068_rule055_user_network_heading_is_nodes(tmp_path):
    p = tmp_path / "file_rec.log"
    write_record_log(p, ("NOPE1", "NOPE2"), idmode=None, landfile="mine.pdf")
    text = read_text(p)
    assert record_heading(text) == "Node(s) not found:"
    assert parse_record_ids(text) == ["NOPE1", "NOPE2"]
    assert "mine.pdf" in text


def test_rule068_ids_are_written_in_full_not_cut_to_20(tmp_path):
    # v1.0 wrote 'ABCDEFGHIJKLMNOPQRST' for this ID (pinned live)
    long_id = "ABCDEFGHIJKLMNOPQRSTUVWXYZ_0123456789_EXTRA"
    p = tmp_path / "file_rec.log"
    write_record_log(p, (long_id, "B"), idmode=None, landfile="plot.pdf")
    assert parse_record_ids(read_text(p)) == [long_id, "B"]


def test_rule068_numbered_in_the_given_order(tmp_path):
    ids = tuple(f"Z{i}" for i in range(12, 0, -1))
    p = tmp_path / "file_rec.log"
    write_record_log(p, ids, idmode="symbol", landfile="plot.pdf")
    assert parse_record_ids(read_text(p)) == list(ids)


def test_rule068_record_file_wording_and_typos_fixed(tmp_path):
    p = tmp_path / "file_rec.log"
    write_record_log(p, ("X",), idmode="symbol", landfile="plot.pdf")
    text = read_text(p)
    assert "record file" in text
    assert "nof found" not in text          # typo fix allowed and expected
    assert "plottet" not in text


def test_rule068_overwrites_an_existing_file(tmp_path):
    p = tmp_path / "file_rec.log"
    p.write_text("stale content OLDGENE\n" * 50)
    write_record_log(p, ("NEW",), idmode="symbol", landfile="plot.pdf")
    text = read_text(p)
    assert "OLDGENE" not in text and parse_record_ids(text) == ["NEW"]


def test_rule068_landfile_with_directory_is_recorded_verbatim(tmp_path):
    p = tmp_path / "file_rec.log"
    write_record_log(p, ("X",), idmode="symbol", landfile="out/dir/land plot.pdf")
    assert "out/dir/land plot.pdf" in read_text(p)
