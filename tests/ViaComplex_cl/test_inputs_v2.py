"""Inputs new in v2: gzip-compressed files (any input), GMT gene sets, Ensembl IDs matched without
their version suffix, and --scale v1 (v1.0's coordinate scaling)."""

from __future__ import annotations

import gzip

import numpy as np
import pytest

from viacomplex.grid import LandscapeError, Settings, rasterise
from viacomplex.io import (GZIP_LIMIT, InputFormatError, read_expression, read_gfags, read_gmt,
                           read_text, strip_ensembl_versions)
from viacomplex.main import main
from viacomplex.network import NetworkFormatError, read_network
from viacomplex.render import Caption, caption_text

from .conftest import shipped

NET = "*edges\nTP53\tBRCA1\nBRCA1\tXPC\nXPC\tATM\nATM\tTP53\n*nodes\nTP53\t0.1\t0.1\nBRCA1\t0.3\t0.8\nXPC\t0.7\t0.5\nATM\t0.9\t0.2\n"


def body(path):
    return [l for l in path.read_text(encoding="latin-1").splitlines() if not l.startswith("Array_")]


class TestGzip:
    def test_any_input_may_be_gzipped(self, tmp_path):
        (tmp_path / "e.dat.gz").write_bytes(gzip.compress(b"ID Gene A B\np1 TP53 1 2\n"))
        (tmp_path / "net.gz").write_bytes(gzip.compress(NET.encode()))
        (tmp_path / "sets").write_bytes(gzip.compress(b"GFAGs Gene\nS TP53\n"))
        assert read_expression(tmp_path / "e.dat.gz").gene_ids == ["TP53"]
        assert read_network(tmp_path / "net.gz").nodes == ("TP53", "BRCA1", "XPC", "ATM")
        assert read_gfags(tmp_path / "sets") == [("S", "TP53")]   # recognised by content, not name

    def test_plain_text_is_unchanged(self, tmp_path):
        (tmp_path / "f").write_bytes(b"caf\xe9\r\n")
        assert read_text(tmp_path / "f") == "caf\xe9\r\n"

    def test_corrupt_gzip_is_an_input_error(self, tmp_path):
        (tmp_path / "e.gz").write_bytes(gzip.compress(b"ID Gene A B\np1 TP53 1 2\n")[:-12])
        with pytest.raises(InputFormatError, match="cannot decompress this gzip file"):
            read_expression(tmp_path / "e.gz")
        (tmp_path / "n.gz").write_bytes(b"\x1f\x8bnot really")
        with pytest.raises(NetworkFormatError, match="cannot decompress"):
            read_network(tmp_path / "n.gz")

    def test_expansion_is_capped(self, tmp_path, monkeypatch):
        monkeypatch.setattr("viacomplex.io.GZIP_LIMIT", 10)
        (tmp_path / "e.gz").write_bytes(gzip.compress(b"ID Gene A B\np1 TP53 1 2\n"))
        with pytest.raises(InputFormatError, match="expands to more than"):
            read_text(tmp_path / "e.gz")
        assert GZIP_LIMIT == 2 * 1024 ** 3

    def test_stat_on_the_gzipped_sample_matches_the_plain_one(self, tmp_path):
        ab = shipped("expression_a_b.dat")
        (tmp_path / "ab.dat.gz").write_bytes(gzip.compress(ab.read_bytes()))
        assert main(["stat", str(ab), "--seed", "1", "--statfile", "a.csv"]) == 0
        assert main(["stat", "ab.dat.gz", "--seed", "1", "--statfile", "b.csv"]) == 0
        assert body(tmp_path / "a.csv") == body(tmp_path / "b.csv")


class TestGmt:
    GMT = ("HALLMARK_P53\thttp://www.gsea-msigdb.org/x\tTP53\tMDM2\tCDKN1A\n"
           "\n"
           "REPAIR\tna\tATM\tBRCA1\t\t\r\n")

    def test_rows(self, tmp_path):
        (tmp_path / "s.gmt").write_text(self.GMT)
        assert read_gmt(tmp_path / "s.gmt") == [("HALLMARK_P53", "TP53"), ("HALLMARK_P53", "MDM2"),
                                                ("HALLMARK_P53", "CDKN1A"), ("REPAIR", "ATM"),
                                                ("REPAIR", "BRCA1")]

    @pytest.mark.parametrize("name", ["s.gmt", "S.GMT", "s.gmt.gz"])
    def test_read_gfags_dispatches_on_the_name(self, tmp_path, name):
        data = self.GMT.encode()
        (tmp_path / name).write_bytes(gzip.compress(data) if name.endswith(".gz") else data)
        assert read_gfags(tmp_path / name)[0] == ("HALLMARK_P53", "TP53")

    @pytest.mark.parametrize("text, message", [
        ("ONLY_A_NAME\n", "line 1: expected a GMT line"),
        ("\tdesc\tTP53\n", "line 1: empty gene-set name"),
        ("A;B\tdesc\tTP53\n", "';' is not allowed in a group name"),
        ("A\tdesc\n", "the GMT file has no genes"),
    ])
    def test_errors(self, tmp_path, text, message):
        (tmp_path / "s.gmt").write_text(text)
        with pytest.raises(InputFormatError, match=message):
            read_gmt(tmp_path / "s.gmt")

    def test_stat_with_gmt_equals_the_two_column_list(self, tmp_path):
        rows = shipped("gfags.dat").read_text(encoding="latin-1").splitlines()[1:]
        sets: dict[str, list[str]] = {}
        for r in rows:
            f = r.split()
            if len(f) >= 2:
                sets.setdefault(f[0], []).append(f[1])
        (tmp_path / "sets.gmt").write_text("".join(f"{k}\tdesc\t" + "\t".join(v) + "\n" for k, v in sets.items()))
        ab = str(shipped("expression_a_b.dat"))
        assert main(["stat", ab, str(shipped("gfags.dat")), "--seed", "2", "--statfile", "a.csv"]) == 0
        assert main(["stat", ab, "sets.gmt", "--seed", "2", "--statfile", "b.csv"]) == 0
        assert body(tmp_path / "a.csv") == body(tmp_path / "b.csv")


class TestEnsemblVersions:
    def test_strip(self):
        ids = ["ENSG00000141510.17", "ENSMUSG00000059552.14", "ENST00000269305.9", "ENSG00000141510",
               "NM_000546.6", "TP53", "ENSG00000182378.14_PAR_Y", "XYZ.1"]
        out, n = strip_ensembl_versions(ids)
        assert out == ["ENSG00000141510", "ENSMUSG00000059552", "ENST00000269305", "ENSG00000141510",
                       "NM_000546.6", "TP53", "ENSG00000182378.14_PAR_Y", "XYZ.1"]
        assert n == 3

    @pytest.fixture
    def files(self, tmp_path):
        (tmp_path / "e.tsv").write_text("gene_id\tc\tt\nENSG00000141510.17\t10\t20\nENSG00000012048.23\t5\t1\n"
                                        "ENSG00000149311.19\t4\t4\nENSG00000154767.16\t2\t9\n")
        (tmp_path / "sets.dat").write_text("GFAGs Gene\nS ENSG00000141510\nS ENSG00000012048.5\n")
        (tmp_path / "net.dat").write_text(NET.replace("TP53", "ENSG00000141510").replace("BRCA1", "ENSG00000012048")
                                          .replace("ATM", "ENSG00000149311").replace("XPC", "ENSG00000154767"))
        return tmp_path

    def test_stat_matches_across_versions(self, files, capsys):
        assert main(["stat", "e.tsv", "sets.dat", "--exp", "t", "--ctr", "c", "--seed", "1"]) == 0
        out = capsys.readouterr()
        assert "2 of 2 list rows matched" in out.out
        assert "(4 in the expression file, 1 in the other input)" in out.err

    def test_keep_versions_matches_as_written(self, files, capsys):
        assert main(["stat", "e.tsv", "sets.dat", "--exp", "t", "--ctr", "c", "--seed", "1", "--keep-versions"]) == 0
        out = capsys.readouterr()
        assert "0 of 2 list rows matched" in out.out and "version suffix" not in out.err

    def test_land_matches_network_nodes(self, files, capsys):
        assert main(["land", "e.tsv", "net.dat", "--samp", "2", "--exp", "t", "--ctr", "c", "--landfile", "a.pdf"]) == 0
        assert "nodes have no data" not in capsys.readouterr().err

    def test_compat_refuses_keep_versions(self, files, capsys):
        assert main(["stat", "e.tsv", "--compat-v1", "--keep-versions"]) == 2


class TestScale:
    SQUARE = np.array([[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [1.0, 1.0], [0.5, 0.5]])

    def grid(self, xy, scale):
        exp = np.array([1.0, 2.0, 3.0, 4.0, 5.0])
        return rasterise(xy, (exp, exp[::-1]), Settings(scale=scale), mode="two_sample")

    def test_same_as_range_when_the_layout_spans_zero_to_its_maximum(self):
        a, b = self.grid(self.SQUARE, "range"), self.grid(self.SQUARE, "v1")
        assert np.array_equal(a.plotted, b.plotted)

    def test_a_layout_away_from_the_origin_is_drawn_smaller(self):
        xy = self.SQUARE * 0.5 + 0.5                      # spans 0.5..1: half of its largest value
        a, b = self.grid(xy, "range"), self.grid(xy, "v1")
        assert np.count_nonzero(b.plotted) < np.count_nonzero(a.plotted)
        assert np.array_equal(self.grid(xy * 3, "v1").plotted, b.plotted)   # still scale-free

    def test_needs_a_positive_coordinate(self):
        with pytest.raises(LandscapeError, match="--scale v1 divides by the largest coordinate"):
            self.grid(-self.SQUARE - 1, "v1")

    def test_unknown_scale(self):
        with pytest.raises(ValueError, match="scale must be one of range, v1"):
            Settings(scale="log")

    def test_cli_and_caption(self, tmp_path, capsys):
        (tmp_path / "net.dat").write_text(NET)
        assert main(["landtop", "net.dat", "--zoom", "100", "--scale", "v1", "--landfile", "a.pdf"]) == 0
        assert 'scale "v1"' in caption_text(Caption(overlap=True, builtin_model=False, settings=Settings(scale="v1")))
        assert "scale" not in caption_text(Caption(overlap=True, builtin_model=False))
        assert main(["land", "--help"]) == 0
        assert "--scale {range,v1}" in capsys.readouterr().out
