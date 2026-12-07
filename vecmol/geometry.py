"""Cartesian geometry operations for VecMol."""

from pathlib import Path

import numpy as np


BOHR_TO_ANGSTROM = 0.529177210903


def read_xyz(filename, units="angstrom"):
    """Read atomic symbols and Cartesian coordinates from an XYZ file."""
    lines = Path(filename).read_text().splitlines()

    if len(lines) < 2:
        raise ValueError("Invalid XYZ file.")

    natoms = int(lines[0])

    if natoms < 1 or len(lines) < natoms + 2:
        raise ValueError("Invalid number of atoms in XYZ file.")

    symbols = []
    coordinates = []

    for line in lines[2:natoms + 2]:
        fields = line.split()

        if len(fields) < 4:
            raise ValueError(f"Invalid XYZ record: {line}")

        symbols.append(fields[0])
        coordinates.append([float(x) for x in fields[1:4]])

    coordinates = np.asarray(coordinates, dtype=float)

    if not np.all(np.isfinite(coordinates)):
        raise ValueError("Non-finite Cartesian coordinates.")

    if units == "bohr":
        coordinates *= BOHR_TO_ANGSTROM
    elif units != "angstrom":
        raise ValueError(f"Unknown coordinate units: {units}")

    return symbols, coordinates


def center_geometry(coordinates):
    """Translate the geometric center to the origin."""
    return coordinates - np.mean(coordinates, axis=0)


def rotation_matrix(angles):
    """Construct a Cartesian rotation matrix from angles in degrees."""
    x, y, z = np.radians(angles)

    cx, sx = np.cos(x), np.sin(x)
    cy, sy = np.cos(y), np.sin(y)
    cz, sz = np.cos(z), np.sin(z)

    rx = np.array([
        [1.0, 0.0, 0.0],
        [0.0, cx, -sx],
        [0.0, sx, cx]
    ])

    ry = np.array([
        [cy, 0.0, sy],
        [0.0, 1.0, 0.0],
        [-sy, 0.0, cy]
    ])

    rz = np.array([
        [cz, -sz, 0.0],
        [sz, cz, 0.0],
        [0.0, 0.0, 1.0]
    ])

    return rz @ ry @ rx


def rotate_geometry(coordinates, angles):
    """Rotate Cartesian coordinates around the x, y and z axes."""
    return coordinates @ rotation_matrix(angles).T


def project_geometry(coordinates):
    """Return orthographic coordinates and atomic depths."""
    return coordinates[:, :2].copy(), coordinates[:, 2].copy()


def distance_matrix(coordinates):
    """Calculate all interatomic distances."""
    differences = (
        coordinates[:, None, :] - coordinates[None, :, :]
    )

    return np.linalg.norm(differences, axis=2)


def bond_angle(coordinates, i, j, k):
    """Calculate the angle i-j-k in degrees."""
    v1 = coordinates[i] - coordinates[j]
    v2 = coordinates[k] - coordinates[j]

    norm = np.linalg.norm(v1) * np.linalg.norm(v2)

    if norm == 0.0:
        raise ValueError("Undefined bond angle.")

    cosine = np.dot(v1, v2) / norm

    return np.degrees(np.arccos(np.clip(cosine, -1.0, 1.0)))

def read_view(filename):
    """Read the rotation matrix from a PyMOL view file."""
    values = np.loadtxt(filename).ravel()

    if values.size != 18:
        raise ValueError("A PyMOL view must contain 18 values.")

    if not np.all(np.isfinite(values)):
        raise ValueError("Non-finite PyMOL view parameters.")

    rotation = values[:9].reshape(3, 3)

    if not np.allclose(
        rotation.T @ rotation,
        np.eye(3),
        atol=1e-5,
        rtol=0.0,
    ):
        raise ValueError("Invalid PyMOL rotation matrix.")

    if not np.isclose(
        np.linalg.det(rotation),
        1.0,
        atol=1e-5,
        rtol=0.0,
    ):
        raise ValueError("Invalid PyMOL rotation determinant.")

    return rotation


def apply_view(coordinates, rotation):
    """Apply a PyMOL viewing orientation."""
    return coordinates @ rotation

def dihedral_angle(coordinates, i, j, k, l):
    """Calculate the signed dihedral angle i-j-k-l in degrees."""
    b1 = coordinates[j] - coordinates[i]
    b2 = coordinates[k] - coordinates[j]
    b3 = coordinates[l] - coordinates[k]

    n1 = np.cross(b1, b2)
    n2 = np.cross(b2, b3)

    norm1 = np.linalg.norm(n1)
    norm2 = np.linalg.norm(n2)
    normb = np.linalg.norm(b2)

    if min(norm1, norm2, normb) < 1e-12:
        raise ValueError("Undefined dihedral angle.")

    n1 /= norm1
    n2 /= norm2
    b2 = b2 / normb

    x = np.dot(n1, n2)
    y = np.dot(np.cross(n1, n2), b2)

    return np.degrees(np.arctan2(y, x))
