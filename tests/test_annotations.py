"""Numerical and structural tests for molecular annotations."""

import xml.etree.ElementTree as ET

import numpy as np
import pytest
import svgwrite

from vecmol.annotations import (
    validate_indices,
    draw_distance,
    draw_angle,
    draw_dihedral,
)


NS = {"svg": "http://www.w3.org/2000/svg"}


@pytest.fixture
def drawing():
    return svgwrite.Drawing(profile="full")


def test_validate_indices():
    assert validate_indices(
        [1, 3, 5], 5
    ) == (0, 2, 4)


@pytest.mark.parametrize(
    "indices",
    [
        [0, 2],
        [1, 6],
        [1, 1],
        [-1, 2],
    ]
)
def test_invalid_indices(indices):
    with pytest.raises(ValueError):
        validate_indices(indices, 5)

def test_distance_annotation(drawing):
    coordinates = np.array([
        [0.0, 0.0, 0.0],
        [3.0, 4.0, 0.0],
    ])

    projected = np.array([
        [0.0, 0.0],
        [300.0, 400.0],
    ])

    draw_distance(
        drawing,
        coordinates,
        projected,
        [1, 2],
        100.0,
    )

    root = ET.fromstring(drawing.tostring())

    labels = root.findall(".//svg:text", NS)
    lines = root.findall(".//svg:line", NS)

    assert len(labels) == 1
    assert labels[0].text == "5.00 Å"
    assert len(lines) == 0

def test_distance_uses_cartesian_geometry(drawing):
    coordinates = np.array([
        [0.0, 0.0, 0.0],
        [3.0, 0.0, 4.0],
    ])

    projected = np.array([
        [0.0, 0.0],
        [300.0, 0.0],
    ])

    draw_distance(
        drawing,
        coordinates,
        projected,
        [1, 2],
        100.0,
    )

    root = ET.fromstring(drawing.tostring())

    assert root.find(
        ".//svg:text", NS
    ).text == "5.00 Å"


def test_angle_annotation(drawing):
    coordinates = np.array([
        [1.0, 0.0, 0.0],
        [0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
    ])

    projected = coordinates[:, :2] * 100.0

    draw_angle(
        drawing,
        coordinates,
        projected,
        [1, 2, 3],
        100.0,
    )

    root = ET.fromstring(drawing.tostring())

    assert root.find(
        ".//svg:text", NS
    ).text == "90.0°"

    assert root.find(
        ".//svg:polyline", NS
    ) is not None


def test_angle_uses_cartesian_geometry(drawing):
    coordinates = np.array([
        [1.0, 0.0, 1.0],
        [0.0, 0.0, 0.0],
        [1.0, 0.0, -1.0],
    ])

    projected = coordinates[:, :2] * 100.0

    draw_angle(
        drawing,
        coordinates,
        projected,
        [1, 2, 3],
        100.0,
    )

    root = ET.fromstring(drawing.tostring())

    assert root.find(
        ".//svg:text", NS
    ).text == "90.0°"


def test_dihedral_annotation(drawing):
    coordinates = np.array([
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 0.0, 1.0],
    ])

    projected = coordinates[:, :2] * 100.0

    draw_dihedral(
        drawing,
        coordinates,
        projected,
        [1, 2, 3, 4],
        100.0,
    )

    root = ET.fromstring(drawing.tostring())

    assert root.find(
        ".//svg:text", NS
    ).text == "90.0°"
