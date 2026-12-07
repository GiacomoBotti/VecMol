"""Tests for normal-mode overlay rendering."""

import xml.etree.ElementTree as ET

import numpy as np
import pytest

from vecmol.modes import mode_geometries
from vecmol.render import (
    overlay_bounds,
    render_mode_overlay,
)
from vecmol.styles import get_style


NS = {"svg": "http://www.w3.org/2000/svg"}


@pytest.fixture
def mode():
    symbols = ["H", "H"]

    equilibrium = np.array([
        [-0.37, 0.0, 0.0],
        [0.37, 0.0, 0.0],
    ])

    displacement = np.array([
        [-0.20, 0.0, 0.0],
        [0.20, 0.0, 0.0],
    ])

    geometries = mode_geometries(
        equilibrium, displacement
    )

    bonds = [(0, 1, "1")]

    return symbols, geometries, bonds


def test_overlay_bounds(mode):
    symbols, geometries, _ = mode

    bounds = overlay_bounds(
        symbols,
        geometries,
        get_style("ball-stick"),
    )

    # Maximum displacement: 0.57 A.
    # Hydrogen radius: 0.12 A.
    # Drawing margin: 0.30 A.
    np.testing.assert_allclose(
        bounds,
        [-0.99, 0.99, -0.42, 0.42],
        atol=1e-12,
    )


def test_overlay_groups(tmp_path, mode):
    filename = tmp_path / "mode.svg"

    render_mode_overlay(filename, *mode)

    root = ET.parse(filename).getroot()
    groups = root.findall("svg:g", NS)

    assert len(groups) == 3

    assert [group.attrib["id"] for group in groups] == [
        "mode-negative",
        "mode-positive",
        "mode-equilibrium",
    ]


def test_overlay_opacity(tmp_path, mode):
    filename = tmp_path / "mode.svg"

    render_mode_overlay(filename, *mode)

    root = ET.parse(filename).getroot()
    groups = root.findall("svg:g", NS)

    opacity = [
        float(group.attrib["opacity"])
        for group in groups
    ]

    assert opacity == pytest.approx([
        0.25, 0.25, 1.0
    ])


def test_overlay_atomic_circles(tmp_path, mode):
    filename = tmp_path / "mode.svg"

    render_mode_overlay(filename, *mode)

    root = ET.parse(filename).getroot()

    assert len(
        root.findall(".//svg:circle", NS)
    ) == 6


def test_overlay_unique_identifiers(tmp_path, mode):
    filename = tmp_path / "mode.svg"

    render_mode_overlay(filename, *mode)

    root = ET.parse(filename).getroot()

    identifiers = [
        element.attrib["id"]
        for element in root.iter()
        if "id" in element.attrib
    ]

    assert len(identifiers) == len(set(identifiers))


def test_overlay_vector_only(tmp_path, mode):
    filename = tmp_path / "mode.svg"

    render_mode_overlay(filename, *mode)

    root = ET.parse(filename).getroot()

    assert root.findall(".//svg:image", NS) == []


def test_overlay_displacement(tmp_path, mode):
    filename = tmp_path / "mode.svg"

    render_mode_overlay(filename, *mode)

    root = ET.parse(filename).getroot()
    groups = root.findall("svg:g", NS)

    positions = []

    for group in groups:

        circles = group.findall(".//svg:circle", NS)

        positions.append([
            float(circle.attrib["cx"])
            for circle in circles
        ])

    negative, positive, equilibrium = np.array(positions)

    # Displacements of 0.20 A correspond to 20 SVG units.
    np.testing.assert_allclose(
        positive - equilibrium,
        [-20.0, 20.0],
        atol=1e-10,
    )

    np.testing.assert_allclose(
        negative - equilibrium,
        [20.0, -20.0],
        atol=1e-10,
    )


def test_overlay_indices(tmp_path, mode):
    filename = tmp_path / "mode.svg"

    render_mode_overlay(
        filename, *mode, indices=True
    )

    root = ET.parse(filename).getroot()
    groups = root.findall("svg:g", NS)

    assert groups[0].findall(".//svg:text", NS) == []
    assert groups[1].findall(".//svg:text", NS) == []

    labels = groups[2].findall(".//svg:text", NS)

    assert [label.text for label in labels] == ["1", "2"]
