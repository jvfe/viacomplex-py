"""caption_text: RULE-070 (five templates; overlap, then builtin model, then two-sample; options
written "level<I3>" from int() of the raw settings) and D-38 ("ViaComplex V2.0").

Expected texts are landplot.f90's LEGEN literals with whitespace squeezed (helpers.py), which is
also what v1.0's caption printer showed (it squeezes runs of spaces, RULE-071).
"""

from __future__ import annotations

import itertools

import pytest

from .helpers import legacy_caption, legacy_model
from viacomplex.grid import Settings
from viacomplex.render import Caption, caption_text


@pytest.mark.parametrize("overlap, builtin, two", list(itertools.product([True, False], repeat=3)))
def test_rule070_template_choice_and_full_text(overlap, builtin, two):
    model = legacy_model(overlap, builtin, two)
    got = caption_text(Caption(overlap=overlap, builtin_model=builtin, two_sample=two))
    assert got == legacy_caption(model)


@pytest.mark.parametrize("overlap, builtin, two, model", [
    (True, True, True, 1), (False, True, True, 2), (False, True, False, 3), (False, False, True, 4),
    (False, False, False, 5),
])
def test_rule070_five_models(overlap, builtin, two, model):
    assert legacy_model(overlap, builtin, two) == model
    text = caption_text(Caption(overlap=overlap, builtin_model=builtin, two_sample=two))
    assert ("Topological Overlap (TO)" in text) == (model == 1)
    assert ("(GMGN)" in text) == (model in (2, 3))
    assert ("z=a/(a+b)" in text) == (model in (2, 4))
    assert ('build on "' in text) == (model != 1)


def test_rule070_default_options_text():
    text = caption_text(Caption(overlap=False, builtin_model=True, two_sample=True))
    assert text.endswith('plot as "3d_graph", build on "edgenode", resolution "level 25", contrast '
                         '"level 50", smoothness "level 50" and zoom "level 50".')


@pytest.mark.parametrize("settings, opts", [
    (Settings(contrast=100), 'resolution "level 25", contrast "level100", smoothness "level 50" and zoom "level 50".'),
    (Settings(contrast=75.9, resolution=0, zoom=5.5, smoothness=99.99),
     'resolution "level  0", contrast "level 75", smoothness "level 99" and zoom "level  5".'),
])
def test_rule070_levels_are_int_of_raw_setting_in_i3(settings, opts):
    # contrast 100 is shown as "level100" although 99 is used (RULE-013); int() truncates
    text = caption_text(Caption(overlap=False, builtin_model=False, settings=settings))
    assert text.endswith(opts)
    assert text == legacy_caption(5, resolution=settings.resolution, contrast=settings.contrast,
                                  smoothness=settings.smoothness, zoom=settings.zoom)


@pytest.mark.parametrize("plot_type, build", [("3d_surface", "node"), ("3d_graph", "edge")])
def test_rule070_plot_type_and_build_are_quoted(plot_type, build):
    text = caption_text(Caption(overlap=False, builtin_model=True, plot_type=plot_type, build=build))
    assert f'plot as "{plot_type}", build on "{build}", ' in text
    assert text == legacy_caption(3, type3d=plot_type, build=build)


def test_rule070_overlap_caption_has_no_build_even_if_given():
    text = caption_text(Caption(overlap=True, builtin_model=False, build="node"))
    assert "build on" not in text and text == legacy_caption(1)


def test_d38_caption_names_viacomplex_v2():
    for overlap, builtin, two in itertools.product([True, False], repeat=3):
        text = caption_text(Caption(overlap=overlap, builtin_model=builtin, two_sample=two))
        assert "ViaComplex V2.0" in text and "V1.0" not in text
