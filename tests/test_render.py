"""Tests for VecMol SVG rendering."""

import xml.etree.ElementTree as ET

import numpy as np
import pytest

from vecmol.render import (
    SVG_SCALE,
    drawing_bounds,
    svg_coordinates,
    render_svg,
    label_extent,
    clip_bond,
    bond_offsets,
    trim_bond,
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


@pytest.mark.parametrize("style", ["ball-stick", "flat", "sketch"])
@pytest.mark.parametrize(
    "order, expected",
    [
        ("dashed", [10.0, 7.0]),
        ("dotted", [2.0, 7.0]),
    ]
)
def test_nonstandard_bonds(tmp_path, style, order, expected):
    filename = tmp_path / "bond.svg"

    render_svg(
        filename,
        ["H", "H"],
        np.array([[0.0, 0.0], [2.0, 0.0]]),
        np.zeros(2),
        [(0, 1, order)],
        style_name=style,
    )

    root = ET.parse(filename).getroot()
    line = root.find(".//svg:line", NS)

    pattern = line.attrib["stroke-dasharray"]

    values = [
        float(value)
        for value in pattern.replace(",", " ").split()
    ]

    np.testing.assert_allclose(values, expected)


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

def test_horizontal_bond_clipping():
    clipped = clip_bond(
        [0.0, 0.0],
        [2.0, 0.0],
        [0.2, 0.3],
        [0.4, 0.3],
    )

    np.testing.assert_allclose(
        clipped,
        [[0.2, 0.0], [1.6, 0.0]],
    )


def test_vertical_bond_clipping():
    clipped = clip_bond(
        [0.0, 0.0],
        [0.0, 2.0],
        [0.2, 0.3],
        [0.4, 0.5],
    )

    np.testing.assert_allclose(
        clipped,
        [[0.0, 0.3], [0.0, 1.5]],
    )


def test_diagonal_bond_clipping():
    clipped = clip_bond(
        [0.0, 0.0],
        [2.0, 2.0],
        [0.2, 0.3],
        [0.2, 0.3],
    )

    np.testing.assert_allclose(
        clipped,
        [[0.2, 0.2], [1.8, 1.8]],
    )


def test_overlapping_labels():
    clipped = clip_bond(
        [0.0, 0.0],
        [0.1, 0.0],
        [0.2, 0.3],
        [0.2, 0.3],
    )

    assert clipped is None

@pytest.mark.parametrize(
    "order, expected",
    [
        ("1", [0.0]),
        ("2", [-0.05, 0.05]),
        ("3", [-0.10, 0.0, 0.10]),
        ("aromatic", [-0.05, 0.05]),
    ]
)
def test_bond_offsets(order, expected):
    np.testing.assert_allclose(
        bond_offsets(order, 0.10),
        expected,
    )

def test_sketch_render(tmp_path, water):
    filename = tmp_path / "water.svg"

    render_svg(filename, *water, style_name="sketch")

    root = ET.parse(filename).getroot()

    assert len(root.findall(".//svg:circle", NS)) == 0
    assert len(root.findall(".//svg:text", NS)) == 3
    assert len(root.findall(".//svg:line", NS)) == 2

@pytest.mark.parametrize(
    "order, expected",
    [
        ("1", 1),
        ("2", 2),
        ("3", 3),
        ("aromatic", 2),
    ]
)
def test_sketch_bond_count(tmp_path, order, expected):
    filename = tmp_path / "bond.svg"

    render_svg(
        filename,
        ["C", "C"],
        np.array([[0.0, 0.0], [1.34, 0.0]]),
        np.zeros(2),
        [(0, 1, order)],
        style_name="sketch",
    )

    root = ET.parse(filename).getroot()

    assert len(root.findall(".//svg:line", NS)) == expected

def test_sketch_double_bond_separation(tmp_path):
    filename = tmp_path / "bond.svg"

    render_svg(
        filename,
        ["C", "C"],
        np.array([[0.0, 0.0], [1.34, 0.0]]),
        np.zeros(2),
        [(0, 1, "2")],
        style_name="sketch",
    )

    root = ET.parse(filename).getroot()
    lines = root.findall(".//svg:line", NS)

    y1 = float(lines[0].attrib["y1"])
    y2 = float(lines[1].attrib["y1"])

    assert abs(y1 - y2) == pytest.approx(7.5)

def test_ball_stick_depth_order(tmp_path):
    filename = tmp_path / "depth.svg"

    render_svg(
        filename,
        ["C", "O"],
        np.array([
            [0.0, 0.0],
            [1.0, 0.0],
        ]),
        np.array([-1.0, 1.0]),
        [(0, 1, "1")],
        style_name="ball-stick",
    )

    root = ET.parse(filename).getroot()

    identifiers = [
        element.attrib["id"]
        for element in root
        if "id" in element.attrib
    ]

    assert identifiers == [
        "atom-C1",
        "bond-1-2-1",
        "bond-1-2-2",
        "atom-O2",
    ]

def test_bond_segment_midpoint(tmp_path):
    filename = tmp_path / "bond.svg"

    render_svg(
        filename,
        ["C", "C"],
        np.array([
            [0.0, 0.0],
            [2.0, 0.0],
        ]),
        np.array([-1.0, 1.0]),
        [(0, 1, "1")],
        style_name="ball-stick",
    )

    root = ET.parse(filename).getroot()
    lines = root.findall(".//svg:line", NS)

    assert len(lines) == 2

    x1 = float(lines[0].attrib["x1"])
    xm1 = float(lines[0].attrib["x2"])

    xm2 = float(lines[1].attrib["x1"])
    x2 = float(lines[1].attrib["x2"])

    assert xm1 == pytest.approx(xm2)
    assert xm1 == pytest.approx(0.5 * (x1 + x2))

def test_trim_bond():
    clipped = trim_bond(
        [0.0, 0.0],
        [2.0, 0.0],
        0.4,
        0.2,
        0.5,
    )

    np.testing.assert_allclose(
        clipped,
        [[0.2, 0.0], [1.9, 0.0]],
        atol=1e-12,
    )


def test_trim_bond_diagonal():
    clipped = trim_bond(
        [0.0, 0.0],
        [3.0, 4.0],
        1.0,
        1.0,
        0.5,
    )

    np.testing.assert_allclose(
        clipped,
        [[0.3, 0.4], [2.7, 3.6]],
        atol=1e-12,
    )


def test_trim_overlapping_bond():
    clipped = trim_bond(
        [0.0, 0.0],
        [0.1, 0.0],
        0.4,
        0.4,
        0.5,
    )

    assert clipped is None

@pytest.mark.parametrize("order", ["dashed", "dotted"])
def test_noncovalent_bond_trimming(tmp_path, order):
    filename = tmp_path / "bond.svg"

    render_svg(
        filename,
        ["O", "H"],
        np.array([[0.0, 0.0], [2.0, 0.0]]),
        np.zeros(2),
        [(0, 1, order)],
        style_name="ball-stick",
    )

    root = ET.parse(filename).getroot()

    line = root.find(".//svg:line", NS)
    circles = root.findall(".//svg:circle", NS)

    oxygen, hydrogen = circles

    x1 = float(line.attrib["x1"])
    x2 = float(line.attrib["x2"])

    xo = float(oxygen.attrib["cx"])
    xh = float(hydrogen.attrib["cx"])

    # Independent reference graphical radii in SVG units.
    assert x1 - xo == pytest.approx(27.36)
    assert xh - x2 == pytest.approx(12.0)

    # Preserve a single continuous dash pattern.
    assert len(root.findall(".//svg:line", NS)) == 1
    assert "stroke-dasharray" in line.attrib

@pytest.mark.parametrize(
    "style, expected",
    [
        ("ball-stick", ["1", "2", "3"]),
        ("flat", ["1", "2", "3"]),
        ("sketch", ["O", "H", "H"]),
    ],
)
def test_atomic_indices(tmp_path, water, style, expected):
    filename = tmp_path / "water.svg"

    render_svg(
        filename,
        *water,
        style_name=style,
        indices=True,
    )

    root = ET.parse(filename).getroot()

    labels = root.findall(".//svg:text", NS)

    assert [label.text for label in labels] == expected

def test_index_position_and_contour(tmp_path, water):
    filename = tmp_path / "water.svg"

    render_svg(
        filename,
        *water,
        style_name="ball-stick",
        indices=True,
    )

    root = ET.parse(filename).getroot()

    for group in root.findall("svg:g", NS):

        circle = group.find("svg:circle", NS)
        label = group.find("svg:text", NS)

        assert float(label.attrib["x"]) == pytest.approx(
            float(circle.attrib["cx"])
        )

        assert float(label.attrib["y"]) == pytest.approx(
            float(circle.attrib["cy"])
        )

        assert label.attrib["fill"] == "#ffffff"
        assert label.attrib["stroke"] == "#000000"

        assert float(
            label.attrib["stroke-width"]
        ) == pytest.approx(0.8)

def test_distance_without_line(tmp_path):
    filename = tmp_path / "distance.svg"

    render_svg(
        filename,
        ["H", "H"],
        np.array([[0.0, 0.0], [3.0, 0.0]]),
        np.array([0.0, 4.0]),
        [],
        style_name="ball-stick",
        cartesian=np.array([
            [0.0, 0.0, 0.0],
            [3.0, 0.0, 4.0],
        ]),
        distances=[[1, 2]],
    )

    root = ET.parse(filename).getroot()

    labels = root.findall(".//svg:text", NS)

    assert len(labels) == 1
    assert labels[0].text == "5.00 Å"

    assert root.findall(".//svg:line", NS) == []

def test_repeated_annotations(tmp_path):
    filename = tmp_path / "distance.svg"

    render_svg(
        filename,
        ["H", "H"],
        np.array([[0.0, 0.0], [2.0, 0.0]]),
        np.zeros(2),
        [],
        cartesian=np.array([
            [0.0, 0.0, 0.0],
            [2.0, 0.0, 0.0],
        ]),
        distances=[[1, 2], [1, 2]],
    )

    root = ET.parse(filename).getroot()

    identifiers = [
        element.attrib["id"]
        for element in root.iter()
        if "id" in element.attrib
    ]

    assert len(identifiers) == len(set(identifiers))

    assert "annotation-distance-1" in identifiers
    assert "annotation-distance-2" in identifiers

def test_missing_annotation_geometry(tmp_path, water):
    filename = tmp_path / "water.svg"

    with pytest.raises(ValueError):
        render_svg(
            filename,
            *water,
            distances=[[1, 2]],
        )

