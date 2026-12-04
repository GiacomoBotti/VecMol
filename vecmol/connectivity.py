"""Molecular connectivity operations for VecMol."""

from pathlib import Path

import numpy as np
from rdkit import Chem

from .geometry import distance_matrix


COVALENT_FACTOR = 1.20

BOND_TYPES = {
    "1",
    "2",
    "3",
    "aromatic",
    "dashed",
    "dotted",
}


def covalent_radii(symbols):
    """Return the covalent radii of the atoms in angstrom."""
    ptable = Chem.GetPeriodicTable()
    radii = []

    for symbol in symbols:
        atomic_number = ptable.GetAtomicNumber(symbol)

        if atomic_number < 1:
            raise ValueError(f"Unknown element: {symbol}")

        radii.append(ptable.GetRcovalent(atomic_number))

    return np.asarray(radii, dtype=float)


def detect_bonds(symbols, coordinates, factor=COVALENT_FACTOR):
    """Determine connectivity from interatomic distances."""
    natoms = len(symbols)

    coordinates = np.asarray(coordinates, dtype=float)

    if coordinates.shape != (natoms, 3):
        raise ValueError("Inconsistent symbols and coordinates.")

    if not np.all(np.isfinite(coordinates)):
        raise ValueError("Non-finite Cartesian coordinates.")

    if not np.isfinite(factor) or factor <= 0.0:
        raise ValueError("Invalid covalent scaling factor.")

    radii = covalent_radii(symbols)
    distances = distance_matrix(coordinates)

    cutoffs = factor * (
        radii[:, None] + radii[None, :]
    )

    bonds = []

    for i in range(natoms):
        for j in range(i + 1, natoms):

            if 0.0 < distances[i, j] <= cutoffs[i, j]:
                bonds.append((i, j, "1"))

    return bonds


def read_connectivity(filename, natoms):
    """Read explicit connectivity from a text file."""
    bonds = []
    seen = set()

    lines = Path(filename).read_text().splitlines()

    for lineno, line in enumerate(lines, start=1):

        # Remove comments and empty lines.
        line = line.split("#", 1)[0].strip()

        if not line:
            continue

        fields = line.split()

        if len(fields) != 3:
            raise ValueError(
                f"Invalid connectivity record at line {lineno}."
            )

        # Convert from one-based to zero-based indices.
        i = int(fields[0]) - 1
        j = int(fields[1]) - 1
        order = fields[2].lower()

        if not (0 <= i < natoms and 0 <= j < natoms):
            raise ValueError(
                f"Invalid atom index at line {lineno}."
            )

        if i == j:
            raise ValueError(
                f"Self-connection at line {lineno}."
            )

        if order not in BOND_TYPES:
            raise ValueError(
                f"Unknown bond type at line {lineno}: {order}"
            )

        # Enforce a unique ordering of atom indices.
        i, j = sorted((i, j))

        if (i, j) in seen:
            raise ValueError(
                f"Duplicate connection at line {lineno}."
            )

        seen.add((i, j))
        bonds.append((i, j, order))

    return sorted(bonds)


def write_connectivity(filename, bonds):
    """Write connectivity using one-based atom indices."""
    lines = ["# Atom1 Atom2 Bond"]

    for i, j, order in sorted(bonds):
        lines.append(f"{i + 1:5d} {j + 1:5d} {order}")

    Path(filename).write_text("\n".join(lines) + "\n")


def get_connectivity(symbols, coordinates, filename=None):
    """Obtain explicit or automatic molecular connectivity."""
    if filename is not None:
        return read_connectivity(filename, len(symbols))

    return detect_bonds(symbols, coordinates)
