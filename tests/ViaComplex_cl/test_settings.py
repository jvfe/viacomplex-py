"""Every v1.0 `set` parameter is an option with v1.0's name, default and range (brief Phase 4 exit
criteria; RULE-036 to RULE-045, RULE-062 defaults). Out-of-range values are usage errors (exit 2)."""
from __future__ import annotations

import argparse

import pytest

import viacomplex
from viacomplex.main import build_parser, main


def _sub(name: str) -> argparse.ArgumentParser:
    parser = build_parser()
    action = next(a for a in parser._actions if isinstance(a, argparse._SubParsersAction))
    return action.choices[name]


def _opt(cmd: str, flag: str) -> argparse.Action:
    p = _sub(cmd)
    for a in p._actions:
        if flag in a.option_strings:
            return a
    raise AssertionError(f"{cmd} has no {flag}")


# (v1.0 set name, command, option, default) — RULE-062's defaults (ViaComplex_cl.f90:384-407)
SETTINGS = [
    ("nboot", "stat", "--nboot", 5000),            # RULE-037
    ("fdrcut", "stat", "--fdrcut", 0.05),          # RULE-038
    ("idmode", "stat", "--idmode", "symbol"),      # RULE-044
    ("idmode", "land", "--idmode", "symbol"),
    ("statfile", "stat", "--statfile", "stat.csv"),  # RULE-043
    ("samp", "land", "--samp", 1),                 # RULE-041 (alias of --samples)
    ("build", "land", "--build", "edgenode"),      # RULE-045
    ("contrast", "land", "--contrast", 50.0),      # RULE-039
    ("zoom", "land", "--zoom", 50.0),
    ("smoothness", "land", "--smoothness", 50.0),
    ("resolution", "land", "--resolution", 25.0),
    ("clockw", "land", "--clockw", "null"),        # RULE-040
    ("type3d", "land", "--type3d", "3d_graph"),    # RULE-042 (alias of --plot-type)
    ("landfile", "land", "--landfile", "plot.pdf"),  # RULE-043
    ("xname", "land", "--xname", "X-axis"),
    ("yname", "land", "--yname", "Y-axis"),
    ("zname", "land", "--zname", "Z-axis"),
]
FIGURE = ["contrast", "zoom", "smoothness", "resolution", "clockw", "type3d", "landfile", "xname",
          "yname", "zname"]


@pytest.mark.parametrize("name,cmd,flag,default", SETTINGS)
def test_rule036_rule062_every_set_parameter_has_an_option_with_v1_default(name, cmd, flag, default):
    a = _opt(cmd, flag)
    assert str(a.default) == str(default), (name, a.default)


@pytest.mark.parametrize("name", FIGURE)
def test_rule039_to_043_figure_settings_also_on_landtop(name):
    a, b = _opt("land", f"--{name}"), _opt("landtop", f"--{name}")
    assert a.default == b.default and a.choices == b.choices


@pytest.mark.parametrize("cmd,flag,choices", [
    ("stat", "--idmode", {"symbol", "unigene", "uniprot", "refseq", "entrez", "emblpeptide", "emblgene"}),
    ("land", "--idmode", {"symbol", "unigene", "uniprot", "refseq", "entrez", "emblpeptide", "emblgene"}),
    ("land", "--samp", {1, 2}),
    ("land", "--build", {"edgenode", "edge", "node"}),
    ("land", "--clockw", {"null", "90", "180", "270"}),
    ("land", "--type3d", {"3d_graph", "3d_surface"}),
])
def test_rule040_041_042_044_045_allowed_values(cmd, flag, choices):
    assert set(_opt(cmd, flag).choices) == choices


@pytest.mark.parametrize("argv", [
    ["stat", "e.dat", "--nboot", "999"], ["stat", "e.dat", "--nboot", "100001"],     # RULE-037
    ["stat", "e.dat", "--nboot", "5000.5"],
    ["stat", "e.dat", "--fdrcut", "-0.01"], ["stat", "e.dat", "--fdrcut", "1.01"],   # RULE-038
    ["land", "e.dat", "--contrast", "101"], ["land", "e.dat", "--zoom", "-1"],       # RULE-039
    ["land", "e.dat", "--resolution", "nan"], ["landtop", "--smoothness", "100.5"],
    ["land", "e.dat", "--clockw", "45"], ["land", "e.dat", "--clockw", "NULL"],      # RULE-040
    ["land", "e.dat", "--samp", "3"],                                                # RULE-041
    ["land", "e.dat", "--type3d", "3D_graph"],                                       # RULE-042
    ["stat", "e.dat", "--idmode", "Symbol"],                                         # RULE-044
    ["land", "e.dat", "--build", "nodes"],                                           # RULE-045
    ["bogus"], [],                                                                   # RULE-033
])
def test_rule033_rule036_to_045_invalid_values_exit_2_nothing_written(argv, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    assert main(argv) == 2
    assert list(tmp_path.iterdir()) == []


@pytest.mark.parametrize("argv", [["stat", "e.dat", "--nboot", "1000"], ["stat", "e.dat", "--nboot", "100000"],
                                  ["stat", "e.dat", "--fdrcut", "0"], ["stat", "e.dat", "--fdrcut", "1"],
                                  ["land", "e.dat", "--contrast", "0"], ["land", "e.dat", "--contrast", "100"],
                                  ["land", "e.dat", "--contrast", "75.5"]])
def test_rule037_038_039_bounds_are_inclusive(argv):
    build_parser().parse_args(argv)   # no UsageError


def test_rule033_info_commands_and_version(capsys):
    assert main(["version"]) == 0 and capsys.readouterr().out.strip() == f"viacomplex {viacomplex.__version__}"
    assert main(["--version"]) == 0
    assert main(["--help"]) == 0
    for cmd in ("about", "citations"):
        assert main([cmd]) == 0
        assert "Castro" in capsys.readouterr().out


def test_q8_ls_and_set_are_gone():
    assert main(["ls"]) == 2 and main(["set", "nboot", "5000"]) == 2


# ------------------------------------------------------------------ review M5 / L6
def test_l6_landtop_network_defaults_to_the_builtin_model():
    assert build_parser().parse_args(["landtop"]).network == "gmmodel"      # RULE-062: gmmodel


@pytest.mark.parametrize("cmd", ["stat", "land"])
def test_rule033_command_without_a_file_exits_2_naming_the_command(cmd, capsys):
    assert main([cmd]) == 2
    err = capsys.readouterr().err
    assert f"viacomplex {cmd}: error:" in err and "viacomplex <command> --help" in err


@pytest.mark.parametrize("argv", [["stat", "e.dat", "--Nboot", "5000"], ["land", "e.dat", "--Samp", "2"],
                                  ["stat", "e.dat", "--nb", "5000"]])
def test_rule036_unknown_case_variant_or_abbreviated_options_exit_2(argv):
    assert main(argv) == 2


@pytest.mark.parametrize("name", ["contrast", "zoom", "smoothness", "resolution"])
def test_l6_numeric_figure_settings_parse_the_same_on_land_and_landtop(name):
    a = build_parser().parse_args(["land", "e.dat", f"--{name}", "75.5"])
    b = build_parser().parse_args(["landtop", f"--{name}", "75.5"])
    assert getattr(a, name) == getattr(b, name) == 75.5


def test_m5_help_command(capsys):
    assert main(["help"]) == 0 and "landtop" in capsys.readouterr().out
    assert main(["help", "stat"]) == 0 and "--nboot" in capsys.readouterr().out
    assert main(["help", "bogus"]) == 2


def test_l5_interrupt_is_exit_130_without_traceback(monkeypatch, capsys):
    import viacomplex.main as m

    def boom(_args):
        raise KeyboardInterrupt
    monkeypatch.setattr(m, "_printer", lambda text: boom)
    assert m.main(["version"]) == 130
    assert "Traceback" not in capsys.readouterr().err
