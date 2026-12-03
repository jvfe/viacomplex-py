"""add_figure_options / settings_from / figure_path: the shared figure options of land and landtop.

  RULE-039 contrast/resolution/zoom/smoothness: a real number in [0, 100], inclusive; fractional
           values accepted; anything else is a usage error (exit 2). Defaults 50/25/50/50.
  RULE-040 --clockw {null,90,180,270}, case-sensitive, default null
  RULE-042 --plot-type {3d_graph,3d_surface}, case-sensitive, default 3d_graph
  RULE-065 --landfile default plot.pdf; figure_path applies the naming rule
"""

from __future__ import annotations

import argparse
from pathlib import Path

import pytest

from viacomplex.grid import Settings
from viacomplex.render import add_figure_options, figure_path, settings_from


def parse(*argv):
    p = argparse.ArgumentParser(prog="t")
    add_figure_options(p)
    return p.parse_args(list(argv))


def rejects(*argv):
    with pytest.raises(SystemExit) as e:
        parse(*argv)
    return e.value.code


def test_rule039_rule040_rule042_defaults():
    a = parse()
    assert (a.landfile, a.plot_type, a.clockw) == ("plot.pdf", "3d_graph", "null")
    assert (a.xname, a.yname, a.zname) == ("X-axis", "Y-axis", "Z-axis")
    assert settings_from(a) == Settings() == Settings(50, 25, 50, 50)
    assert figure_path(a) == Path("plot.pdf")


@pytest.mark.parametrize("option", ["contrast", "resolution", "zoom", "smoothness"])
@pytest.mark.parametrize("text, value", [("0", 0.0), ("100", 100.0), ("75.5", 75.5), ("1e1", 10.0),
                                         ("100.0", 100.0), ("0.001", 0.001), (" 5", 5.0)])
def test_rule039_accepted_values(option, text, value):
    a = parse(f"--{option}", text)
    assert getattr(a, option) == value
    assert getattr(settings_from(a), option) == value


@pytest.mark.parametrize("option", ["contrast", "resolution", "zoom", "smoothness"])
@pytest.mark.parametrize("text", ["100.0001", "101", "-0.1", "-1", "nan", "inf", "-inf", "abc", "", "50%"])
def test_rule039_out_of_range_or_not_a_number_is_usage_error(option, text, capsys):
    assert rejects(f"--{option}={text}") == 2
    assert "0 to 100" in capsys.readouterr().err


def test_rule039_settings_from_passes_every_value():
    a = parse("--contrast", "12.5", "--resolution", "3.333333", "--zoom", "0", "--smoothness", "99.9")
    assert settings_from(a) == Settings(contrast=12.5, resolution=3.333333, zoom=0.0, smoothness=99.9)


@pytest.mark.parametrize("value", ["null", "90", "180", "270"])
def test_rule040_clockw_values(value):
    assert parse("--clockw", value).clockw == value


@pytest.mark.parametrize("value", ["NULL", "45", "360", "-90", ""])
def test_rule040_clockw_others_rejected(value):
    assert rejects(f"--clockw={value}") == 2


@pytest.mark.parametrize("value", ["3d_graph", "3d_surface"])
def test_rule042_plot_type_values(value):
    assert parse("--plot-type", value).plot_type == value


@pytest.mark.parametrize("value", ["surface", "3D_GRAPH", "2d", ""])
def test_rule042_plot_type_others_rejected(value):
    assert rejects(f"--plot-type={value}") == 2


@pytest.mark.parametrize("landfile, path", [("fig", "fig.pdf"), ("fig.eps", "fig.eps"), ("x.PS", "x.PS"),
                                            ("dir/fig.jpg", "dir/fig.jpg.pdf")])
def test_rule065_figure_path(landfile, path):
    assert figure_path(parse("--landfile", landfile)) == Path(path)


def test_axis_names():
    a = parse("--xname", "Pos A", "--yname", "Pos B", "--zname", "Signal")
    assert (a.xname, a.yname, a.zname) == ("Pos A", "Pos B", "Signal")
