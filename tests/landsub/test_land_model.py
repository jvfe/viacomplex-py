"""viacomplex.land.load_builtin_model / load_model: the built-in genome-maintenance model.

Legacy: landsub.f90:64-160.
  RULE-055 no network argument -> netmod.ini + codes.ini
  RULE-056 (marked WRONG) v1.0 joined codes.ini row i to node i by position, 180 hard-coded.
           Q2j replacement: join node label to ORD_NETWORK by ID; a node with no ORD row, an ORD
           row with no node, or a duplicate ORD raises ModelError; no hard-coded 180.
           On the shipped files the ID join must equal the legacy positional join.
  RULE-044 the 7 idmodes, case-sensitive; unknown -> ValueError
"""

from __future__ import annotations

import pytest

from .conftest import CODES_COLUMN, IDMODES, shipped
from .helpers import ref_codes_column, write
from viacomplex.land import IDMODES as LAND_IDMODES
from viacomplex.land import ModelError, load_builtin_model, load_model
from viacomplex.network import NetworkFormatError

HEADER = ("ORD_NETWORK\tGene_Symbol\tEntrez_Gene_ID\tRefSeq\tUniProt_ID\tEnsembl_Gene_ID\t"
          "Ensembl_Peptide_ID\tUniGene_ID")


def codes_row(ord_: str, sym: str) -> str:
    return "\t".join([ord_, sym, f"E{sym}", f"NM_{sym}", f"U{sym}", f"ENSG{sym}", f"ENSP{sym}", f"Hs.{sym}"])


def model_files(tmp_path, labels, rows, *, edges=None):
    """labels: node labels of the network in order; rows: [(ORD, symbol)] codes rows in order."""
    edges = edges or [(labels[0], labels[1])]
    net = "*edges\n" + "".join(f"{a}\t{b}\n" for a, b in edges) + "*nodes\n"
    net += "".join(f"{lab}\t{i / 10}\t{i / 20}\n" for i, lab in enumerate(labels))
    codes = HEADER + "\r\n" + "".join(codes_row(o, s) + "\r\n" for o, s in rows)
    return write(tmp_path / "netmod.ini", net), write(tmp_path / "codes.ini", codes)


# ----------------------------------------------------------------------------- idmodes
def test_rule044_idmodes_are_the_seven_namespaces():
    assert set(LAND_IDMODES) == set(IDMODES)
    assert len(LAND_IDMODES) == 7


@pytest.mark.parametrize("bad", ["Symbol", "SYMBOL", "gene", "", "ensembl", "emblpep"])
def test_rule044_unknown_idmode_is_a_value_error(bad):
    with pytest.raises(ValueError):
        load_builtin_model(bad)


# ----------------------------------------------------------------------------- shipped model
class TestBuiltinModel:
    @pytest.mark.parametrize("idmode", IDMODES)
    def test_rule056_q2j_id_join_equals_legacy_positional_join_on_shipped_files(self, idmode):
        net, genes = load_builtin_model(idmode)
        expected = ref_codes_column(shipped("codes.ini"), CODES_COLUMN[idmode])
        assert len(expected) == 180
        assert list(genes) == expected
        assert isinstance(genes, tuple)

    def test_rule055_builtin_network_is_netmod_ini(self):
        net, _ = load_builtin_model("symbol")
        assert net.nodes == tuple(str(i) for i in range(1, 181))
        assert len(net.links) == 1175
        assert net.coords[0].tolist() == [0.5381, 0.6085]

    @pytest.mark.parametrize("idmode,first,last", [
        ("symbol", "AIFM1", None),
        ("entrez", "9131", "2547"),
        ("refseq", "NM_145812", None),
        ("uniprot", "O95831", None),
        ("emblgene", "ENSG00000156709", None),
        ("emblpeptide", "ENSP00000287295", None),
        ("unigene", "Hs.424932", None),
    ])
    def test_rule056_node_1_id_per_idmode(self, idmode, first, last):
        _, genes = load_builtin_model(idmode)
        assert genes[0] == first
        if last is not None:
            assert genes[179] == last

    def test_rule056_symbol_node_2_is_akt1(self):
        assert load_builtin_model("symbol")[1][1] == "AKT1"


# ----------------------------------------------------------------------------- synthetic models
class TestLoadModelJoin:
    def test_q2j_small_model_of_five_nodes_no_hard_coded_180(self, tmp_path):
        labels = ["1", "2", "3", "4", "5"]
        n, c = model_files(tmp_path, labels, [(l, f"G{l}") for l in labels])
        net, genes = load_model(n, c, "symbol")
        assert genes == ("G1", "G2", "G3", "G4", "G5")
        assert len(net.nodes) == 5

    def test_q2j_join_is_by_ord_not_by_row_position(self, tmp_path):
        # codes rows in reverse order: positional join (v1.0) would give node 1 -> G3
        labels = ["1", "2", "3"]
        n, c = model_files(tmp_path, labels, [("3", "G3"), ("2", "G2"), ("1", "G1")])
        assert load_model(n, c, "symbol")[1] == ("G1", "G2", "G3")

    def test_q2j_join_follows_network_node_order(self, tmp_path):
        labels = ["2", "3", "1"]
        n, c = model_files(tmp_path, labels, [("1", "G1"), ("2", "G2"), ("3", "G3")])
        assert load_model(n, c, "symbol")[1] == ("G2", "G3", "G1")

    @pytest.mark.parametrize("idmode,expected", [
        ("symbol", ("GA", "GB")), ("entrez", ("EGA", "EGB")), ("refseq", ("NM_GA", "NM_GB")),
        ("uniprot", ("UGA", "UGB")), ("emblgene", ("ENSGGA", "ENSGGB")),
        ("emblpeptide", ("ENSPGA", "ENSPGB")), ("unigene", ("Hs.GA", "Hs.GB")),
    ])
    def test_rule056_column_per_idmode(self, tmp_path, idmode, expected):
        n, c = model_files(tmp_path, ["1", "2"], [("1", "GA"), ("2", "GB")])
        assert load_model(n, c, idmode)[1] == expected

    def test_q2j_node_without_ord_row_is_a_model_error(self, tmp_path):
        n, c = model_files(tmp_path, ["1", "2", "3"], [("1", "G1"), ("2", "G2")])
        with pytest.raises(ModelError):
            load_model(n, c, "symbol")

    def test_q2j_ord_row_without_node_is_a_model_error(self, tmp_path):
        n, c = model_files(tmp_path, ["1", "2"], [("1", "G1"), ("2", "G2"), ("3", "G3")])
        with pytest.raises(ModelError):
            load_model(n, c, "symbol")

    def test_q2j_duplicate_ord_is_a_model_error(self, tmp_path):
        n, c = model_files(tmp_path, ["1", "2"], [("1", "G1"), ("2", "G2"), ("2", "G2b")])
        with pytest.raises(ModelError):
            load_model(n, c, "symbol")

    def test_q2j_same_count_but_different_ids_is_a_model_error(self, tmp_path):
        n, c = model_files(tmp_path, ["1", "2", "3"], [("1", "G1"), ("2", "G2"), ("4", "G4")])
        with pytest.raises(ModelError):
            load_model(n, c, "symbol")

    def test_q2j_181_node_model_loads(self, tmp_path):
        # v1.0 overran codename(180) here (SEC-016)
        labels = [str(i) for i in range(1, 182)]
        n, c = model_files(tmp_path, labels, [(l, f"G{l}") for l in labels])
        net, genes = load_model(n, c, "symbol")
        assert len(genes) == 181 and genes[-1] == "G181"

    def test_model_error_is_a_value_error(self):
        assert issubclass(ModelError, ValueError)

    def test_unknown_idmode_with_load_model_is_a_value_error(self, tmp_path):
        n, c = model_files(tmp_path, ["1", "2"], [("1", "G1"), ("2", "G2")])
        with pytest.raises(ValueError):
            load_model(n, c, "nope")

    def test_malformed_model_network_is_an_error(self, tmp_path):
        # the contract does not say whether load_model wraps the reader's error; either is fine
        _, c = model_files(tmp_path, ["1", "2"], [("1", "G1"), ("2", "G2")])
        n = write(tmp_path / "bad.ini", "*edges\n1 2\n")
        with pytest.raises((NetworkFormatError, ModelError)):
            load_model(n, c, "symbol")
