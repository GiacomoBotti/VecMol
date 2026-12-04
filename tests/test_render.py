"""Tests for VecMol SVG rendering."""

import xml.etree.ElementTree as ET

import numpy as np
import pytest

from vecmol.render import (
    SVG_SCALE,
    drawing_bounds,
    svg_coordinates,
    render_svg,
)

from vecmol.styles import get_style


NS = {"svg": "http://www.w3.org/2000/svg"}


@pytest.fixture
def water():
    symbols = ["O", "H", "H"]

    projected = np.array([
        [0.0000, 0.0000],
        [0.7586, 0.5043],
        [-0.7586, 0.5043],
    ])

    depth = np.zeros(3)

    bonds = [
        (0, 1, "1"),
        (0, 2, "1"),
    ]

    return symbols, projected, depth, bonds


def test_drawing_bounds():
    symbols = ["C"]
    projected = np.array([[0.0, 0.0]])

    style = get_style("flat")

    bounds = drawing_bounds(symbols, projected, style)

    expected = 0.306 + 0.300 + 0.0125

    np.testing.assert_allclose(
        bounds,
        [-expected, expected, -expected, expected],
    )


def test_svg_coordinates():
    projected = np.array([
        [0.0, 0.0],
        [1.0, 1.0],
    ])

    bounds = (-1.0, 2.0, -1.0, 2.0)

    expected = np.array([
        [100.0, 200.0],
        [200.0, 100.0],
    ])

    np.testing.assert_allclose(
        svg_coordinates(projected, bounds),
        expected,
    )


def test_flat_render(tmp_path, water):
    filename = tmp_path / "water.svg"

    render_svg(filename, *water, style_name="flat")

    root = ET.parse(filename).getroot()

    circles = root.findall(".//svg:circle", NS)
    lines = root.findall(".//svg:line", NS)
    labels = root.findall(".//svg:text", NS)

    assert len(circles) == 3
    assert len(lines) == 2
    assert len(labels) == 3

    assert [label.text for label in labels] == [
        "O", "H", "H"
    ]

    assert all(
        circle.attrib["fill"] == "#ffffff"
        for circle in circles
    )


def test_ball_stick_render(tmp_path, water):
    filename = tmp_path / "water.svg"

    render_svg(filename, *water, style_name="ball-stick")

    root = ET.parse(filename).getroot()

    circles = root.findall(".//svg:circle", NS)
    labels = root.findall(".//svg:text", NS)

    assert len(circles) == 3
    assert len(labels) == 0

    assert circles[0].attrib["fill"] == "#ff2211"


def test_vector_only(tmp_path, water):
    filename = tmp_path / "water.svg"

    render_svg(filename, *water)

    root = ET.parse(filename).getroot()

    assert root.findall(".//svg:image", NS) == []


def test_object_identifiers(tmp_path, water):
    filename = tmp_path / "water.svg"

    render_svg(filename, *water)

    root = ET.parse(filename).getroot()

    identifiers = {
        element.attrib["id"]
        for element in root.iter()
        if "id" in element.attrib
    }

    expected = {
        "atom-O1",
        "atom-H2",
        "atom-H3",
        "bond-1-2",
        "bond-1-3",
    }

    assert expected.issubset(identifiers)


def test_depth_order(tmp_path):
    filename = tmp_path / "depth.svg"

    symbols = ["C", "O"]
    projected = np.zeros((2, 2))
    depth = np.array([1.0, -1.0])

    render_svg(
        filename,
        symbols,
        projected,
        depth,
        [],
    )

    root = ET.parse(filename).getroot()

    groups = root.findall("svg:g", NS)

    assert groups[0].attrib["id"] == "atom-O2"
    assert groups[1].attrib["id"] == "atom-C1"


@pytest.mark.parametrize("order", ["dashed", "dotted"])
def test_nonstandard_bonds(tmp_path, order):
    filename = tmp_path / "bond.svg"

    render_svg(
        filename,
        ["H", "H"],
        np.array([[0.0, 0.0], [2.0, 0.0]]),
        np.zeros(2),
        [(0, 1, order)],
    )

    root = ET.parse(filename).getroot()

    line = root.find(".//svg:line", NS)

    assert "stroke-dasharray" in line.attrib


def test_multiple_bonds_suppressed(tmp_path):
    filename = tmp_path / "bond.svg"

    render_svg(
        filename,
        ["C", "C"],
        np.array([[0.0, 0.0], [1.34, 0.0]]),
        np.zeros(2),
        [(0, 1, "2")],
        style_name="flat",
    )

    root = ET.parse(filename).getroot()

    assert len(root.findall(".//svg:line", NS)) == 1


def test_sketch_not_implemented(tmp_path, water):
    filename = tmp_path / "water.svg"

    with pytest.raises(NotImplementedError):
        render_svg(filename, *water, style_name="sketch")

def test_ball_stick_outlines(tmp_path, water):
    filename = tmp_path / "water.svg"

    render_svg(filename, *water, style_name="ball-stick")

    root = ET.parse(filename).getroot()
    circles = root.findall(".//svg:circle", NS)

    assert float(circles[0].attrib["stroke-width"]) == 0.0

    for circle in circles[1:]:
        assert float(circle.attrib["stroke-width"]) == 1.0


def test_hydrogen_bond_width(tmp_path, water):
    filename = tmp_path / "water.svg"

    render_svg(filename, *water, style_name="ball-stick")

    root = ET.parse(filename).getroot()
    lines = root.findall(".//svg:line", NS)

    for line in lines:
        assert float(line.attrib["stroke-width"]) == pytest.approx(3.5)
