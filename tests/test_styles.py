"""Tests for VecMol graphical styles."""

from dataclasses import FrozenInstanceError

import pytest

from vecmol.styles import (
    ATOM_RADII,
    STYLES,
    DEFAULT_ATOM_RADIUS,
    DEFAULT_ATOM_COLOR,
    get_style,
    atom_radius,
    atom_color,
)


def test_available_styles():
    assert set(STYLES) == {
        "ball-stick",
        "flat",
        "sketch",
    }


def test_ball_stick():
    style = get_style("ball-stick")

    assert style.draw_atoms
    assert not style.draw_labels
    assert style.element_colors
    assert not style.multiple_bonds


def test_flat():
    style = get_style("flat")

    assert style.draw_atoms
    assert style.draw_labels
    assert not style.element_colors
    assert not style.multiple_bonds


def test_sketch():
    style = get_style("sketch")

    assert not style.draw_atoms
    assert style.draw_labels
    assert not style.element_colors
    assert style.multiple_bonds


@pytest.mark.parametrize(
    "symbol, expected",
    [
        ("H", 1.20 * 0.10),
        ("C", 1.70 * 0.18),
        ("N", 1.55 * 0.18),
        ("O", 1.52 * 0.18),
        ("S", 1.80 * 0.18),
    ]
)
def test_atomic_radii(symbol, expected):
    assert atom_radius(symbol) == pytest.approx(expected)


def test_positive_radii():
    assert all(radius > 0.0 for radius in ATOM_RADII.values())


def test_default_radius():
    assert atom_radius("He") == DEFAULT_ATOM_RADIUS


def test_ball_stick_colors():
    style = get_style("ball-stick")

    assert atom_color("C", style) == "#333333"
    assert atom_color("H", style) == "#fafafa"
    assert atom_color("N", style) == "#0000ff"


def test_flat_colors():
    style = get_style("flat")

    for symbol in ATOM_RADII:
        assert atom_color(symbol, style) == "#ffffff"


def test_default_color():
    style = get_style("ball-stick")

    assert atom_color("He", style) == DEFAULT_ATOM_COLOR


def test_bond_width():
    style = get_style("ball-stick")

    assert style.bond_width == pytest.approx(2.0 * 0.04)


def test_invalid_style():
    with pytest.raises(ValueError):
        get_style("spacefill")


def test_immutable_style():
    style = get_style("flat")

    with pytest.raises(FrozenInstanceError):
        style.bond_width = 1.0


@pytest.mark.parametrize("name", STYLES)
def test_positive_dimensions(name):
    style = get_style(name)

    assert style.atom_outline_width >= 0.0
    assert style.hydrogen_outline_width >= 0.0
    assert style.hydrogen_bond_width > 0.0
    assert style.bond_width > 0.0
    assert style.bond_separation > 0.0
    assert style.font_size > 0.0
    assert style.dash_length > 0.0
    assert style.dash_gap > 0.0
    assert style.dot_length > 0.0
    assert style.dot_gap > 0.0
    assert style.margin > 0.0
