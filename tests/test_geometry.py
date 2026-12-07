"""Numerical tests for Cartesian geometry operations."""

import numpy as np
import pytest

from vecmol.geometry import (
    BOHR_TO_ANGSTROM,
    read_xyz,
    center_geometry,
    rotation_matrix,
    rotate_geometry,
    project_geometry,
    distance_matrix,
    bond_angle,
    read_view,
    apply_view,
    dihedral_angle,
)


def test_read_xyz(tmp_path):
    filename = tmp_path / "water.xyz"

    filename.write_text(
        "3\n"
        "Water\n"
        "O  0.0  0.0  0.0\n"
        "H  1.0  0.0  0.0\n"
        "H  0.0  1.0  0.0\n"
    )

    symbols, coordinates = read_xyz(filename)

    assert symbols == ["O", "H", "H"]
    assert coordinates.shape == (3, 3)
    assert coordinates[1, 0] == pytest.approx(1.0)

    _, coordinates = read_xyz(filename, units="bohr")

    assert coordinates[1, 0] == pytest.approx(BOHR_TO_ANGSTROM)


def test_center_geometry():
    coordinates = np.array([
        [1.0, 2.0, 3.0],
        [3.0, 4.0, 5.0]
    ])

    centered = center_geometry(coordinates)

    np.testing.assert_allclose(
        centered.mean(axis=0), 0.0, atol=1e-12
    )


def test_rotation_matrix():
    rotation = rotation_matrix([30.0, 45.0, 60.0])

    np.testing.assert_allclose(
        rotation.T @ rotation, np.eye(3), atol=1e-12
    )

    assert np.linalg.det(rotation) == pytest.approx(1.0)


def test_rotation_90():
    coordinates = np.array([[1.0, 0.0, 0.0]])

    rotated = rotate_geometry(coordinates, [0.0, 0.0, 90.0])

    np.testing.assert_allclose(
        rotated, [[0.0, 1.0, 0.0]], atol=1e-12
    )


def test_distance_invariance():
    coordinates = np.array([
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0]
    ])

    rotated = rotate_geometry(coordinates, [30.0, 45.0, 60.0])

    np.testing.assert_allclose(
        distance_matrix(coordinates),
        distance_matrix(rotated),
        atol=1e-12
    )


def test_projection():
    coordinates = np.array([[1.0, 2.0, 3.0]])

    projected, depth = project_geometry(coordinates)

    np.testing.assert_allclose(projected, [[1.0, 2.0]])
    np.testing.assert_allclose(depth, [3.0])


def test_distance_matrix():
    coordinates = np.array([
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0]
    ])

    expected = np.array([
        [0.0, 1.0, 1.0],
        [1.0, 0.0, np.sqrt(2.0)],
        [1.0, np.sqrt(2.0), 0.0]
    ])

    np.testing.assert_allclose(
        distance_matrix(coordinates), expected
    )


def test_bond_angle():
    coordinates = np.array([
        [1.0, 0.0, 0.0],
        [0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0]
    ])

    assert bond_angle(coordinates, 0, 1, 2) == pytest.approx(90.0)

def test_read_view(tmp_path):
    filename = tmp_path / "molecule.view"

    values = [
         0.0, 1.0, 0.0,
        -1.0, 0.0, 0.0,
         0.0, 0.0, 1.0,
         0.0, 0.0, -10.0,
         0.0, 0.0, 0.0,
         5.0, 15.0, -20.0,
    ]

    filename.write_text(
        "# PyMOL viewing transformation\n"
        + "\n".join(map(str, values))
        + "\n"
    )

    expected = np.array([
        [0.0, 1.0, 0.0],
        [-1.0, 0.0, 0.0],
        [0.0, 0.0, 1.0],
    ])

    np.testing.assert_allclose(
        read_view(filename), expected
    )


def test_apply_view():
    coordinates = np.array([
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
    ])

    rotation = np.array([
        [0.0, 1.0, 0.0],
        [-1.0, 0.0, 0.0],
        [0.0, 0.0, 1.0],
    ])

    expected = np.array([
        [0.0, 1.0, 0.0],
        [-1.0, 0.0, 0.0],
    ])

    np.testing.assert_allclose(
        apply_view(coordinates, rotation),
        expected,
        atol=1e-12,
    )


def test_view_distance_invariance():
    coordinates = np.array([
        [1.0, 2.0, 3.0],
        [4.0, 5.0, 6.0],
    ])

    rotation = rotation_matrix([30.0, 45.0, 60.0])

    transformed = apply_view(coordinates, rotation)

    np.testing.assert_allclose(
        distance_matrix(coordinates),
        distance_matrix(transformed),
        atol=1e-12,
    )


@pytest.mark.parametrize(
    "values",
    [
        [0.0] * 18,
        [1.0] * 18,
        [0.0] * 9,
    ],
)
def test_invalid_view(tmp_path, values):
    filename = tmp_path / "invalid.view"

    filename.write_text(
        "\n".join(map(str, values))
    )

    with pytest.raises(ValueError):
        read_view(filename)

@pytest.mark.parametrize(
    "angle",
    [0.0, 30.0, 60.0, 90.0, 120.0, 180.0, -45.0, -90.0]
)
def test_dihedral_angle(angle):
    theta = np.radians(angle)

    coordinates = np.array([
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, np.cos(theta), np.sin(theta)],
    ])

    result = dihedral_angle(coordinates, 0, 1, 2, 3)

    assert result == pytest.approx(angle, abs=1e-10)


def test_dihedral_rotation_invariance():
    coordinates = np.array([
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 0.5, 0.5],
    ])

    rotated = rotate_geometry(
        coordinates, [30.0, 45.0, 60.0]
    )

    assert dihedral_angle(
        rotated, 0, 1, 2, 3
    ) == pytest.approx(45.0)


def test_undefined_dihedral():
    coordinates = np.array([
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [2.0, 0.0, 0.0],
        [3.0, 0.0, 0.0],
    ])

    with pytest.raises(ValueError):
        dihedral_angle(coordinates, 0, 1, 2, 3)
