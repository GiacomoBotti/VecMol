"""Tests for molecular connectivity operations."""

import numpy as np
import pytest

from vecmol.connectivity import (
    covalent_radii,
    detect_bonds,
    read_connectivity,
    write_connectivity,
    get_connectivity,
    determine_bond_orders,
)


def test_covalent_radii():
    radii = covalent_radii(["H", "C", "N", "O"])

    expected = [0.31, 0.76, 0.71, 0.66]

    np.testing.assert_allclose(
        radii, expected, atol=1e-12
    )


def test_water_connectivity():
    symbols = ["O", "H", "H"]

    coordinates = np.array([
        [0.0000, 0.0, 0.0000],
        [0.7586, 0.0, 0.5043],
        [-0.7586, 0.0, 0.5043]
    ])

    expected = [
        (0, 1, "1"),
        (0, 2, "1")
    ]

    assert detect_bonds(symbols, coordinates) == expected


def test_methane_connectivity():
    symbols = ["C", "H", "H", "H", "H"]

    a = 1.09 / np.sqrt(3.0)

    coordinates = np.array([
        [0.0, 0.0, 0.0],
        [a, a, a],
        [a, -a, -a],
        [-a, a, -a],
        [-a, -a, a]
    ])

    expected = [
        (0, 1, "1"),
        (0, 2, "1"),
        (0, 3, "1"),
        (0, 4, "1")
    ]

    assert detect_bonds(symbols, coordinates) == expected


@pytest.mark.parametrize(
    "distance, expected",
    [
        (0.740, [(0, 1, "1")]),
        (0.750, []),
        (3.000, []),
    ]
)
def test_hydrogen_cutoff(distance, expected):
    symbols = ["H", "H"]

    coordinates = np.array([
        [0.0, 0.0, 0.0],
        [distance, 0.0, 0.0]
    ])

    assert detect_bonds(symbols, coordinates) == expected


def test_isolated_atom():
    symbols = ["He"]
    coordinates = np.zeros((1, 3))

    assert detect_bonds(symbols, coordinates) == []


def test_read_connectivity(tmp_path):
    filename = tmp_path / "molecule.bonds"

    filename.write_text(
        "# Atom1 Atom2 Bond\n"
        "1 2 1\n"
        "2 3 2\n"
        "3 4 3\n"
        "4 5 aromatic\n"
        "5 6 dashed\n"
        "1 6 dotted\n"
    )

    expected = [
        (0, 1, "1"),
        (0, 5, "dotted"),
        (1, 2, "2"),
        (2, 3, "3"),
        (3, 4, "aromatic"),
        (4, 5, "dashed")
    ]

    assert read_connectivity(filename, 6) == expected


def test_reversed_indices(tmp_path):
    filename = tmp_path / "molecule.bonds"
    filename.write_text("2 1 1\n")

    assert read_connectivity(filename, 2) == [(0, 1, "1")]


def test_connectivity_roundtrip(tmp_path):
    filename = tmp_path / "molecule.bonds"

    bonds = [
        (0, 1, "1"),
        (1, 2, "2"),
        (2, 3, "dashed")
    ]

    write_connectivity(filename, bonds)

    assert read_connectivity(filename, 4) == bonds


@pytest.mark.parametrize(
    "content",
    [
        "0 2 1\n",
        "1 4 1\n",
        "1 1 1\n",
        "1 2 unknown\n",
        "1 2 1\n2 1 1\n",
        "1 2\n",
    ]
)
def test_invalid_connectivity(tmp_path, content):
    filename = tmp_path / "invalid.bonds"
    filename.write_text(content)

    with pytest.raises(ValueError):
        read_connectivity(filename, 3)


def test_explicit_connectivity_priority(tmp_path):
    symbols = ["H", "H"]

    coordinates = np.array([
        [0.0, 0.0, 0.0],
        [3.0, 0.0, 0.0]
    ])

    filename = tmp_path / "molecule.bonds"
    filename.write_text("1 2 dashed\n")

    assert get_connectivity(symbols, coordinates) == []

    assert get_connectivity(
        symbols, coordinates, filename
    ) == [(0, 1, "dashed")]

def test_water_bond_orders():
    symbols = ["O", "H", "H"]

    bonds = [
        (0, 1, "1"),
        (0, 2, "1"),
    ]

    assert determine_bond_orders(symbols, bonds) == bonds

def test_methane_bond_orders():
    symbols = ["C", "H", "H", "H", "H"]

    bonds = [
        (0, 1, "1"),
        (0, 2, "1"),
        (0, 3, "1"),
        (0, 4, "1"),
    ]

    assert determine_bond_orders(symbols, bonds) == bonds

def test_ethylene_bond_orders():
    symbols = ["C", "C", "H", "H", "H", "H"]

    bonds = [
        (0, 1, "1"),
        (0, 2, "1"),
        (0, 3, "1"),
        (1, 4, "1"),
        (1, 5, "1"),
    ]

    expected = [
        (0, 1, "2"),
        (0, 2, "1"),
        (0, 3, "1"),
        (1, 4, "1"),
        (1, 5, "1"),
    ]

    assert determine_bond_orders(symbols, bonds) == expected

def test_acetylene_bond_orders():
    symbols = ["C", "C", "H", "H"]

    bonds = [
        (0, 1, "1"),
        (0, 2, "1"),
        (1, 3, "1"),
    ]

    expected = [
        (0, 1, "3"),
        (0, 2, "1"),
        (1, 3, "1"),
    ]

    assert determine_bond_orders(symbols, bonds) == expected

def test_carbon_dioxide_bond_orders():
    symbols = ["O", "C", "O"]

    bonds = [
        (0, 1, "1"),
        (1, 2, "1"),
    ]

    expected = [
        (0, 1, "2"),
        (1, 2, "2"),
    ]

    assert determine_bond_orders(symbols, bonds) == expected

def test_benzene_bond_orders():
    symbols = ["C"] * 6 + ["H"] * 6

    bonds = [
        (0, 1, "1"),
        (1, 2, "1"),
        (2, 3, "1"),
        (3, 4, "1"),
        (4, 5, "1"),
        (0, 5, "1"),
    ]

    bonds += [
        (i, i + 6, "1")
        for i in range(6)
    ]

    expected = [
        (i, j, "aromatic" if j < 6 else "1")
        for i, j, order in bonds
    ]

    assert determine_bond_orders(
        symbols, bonds
    ) == sorted(expected)

def test_ammonium_bond_orders():
    symbols = ["N", "H", "H", "H", "H"]

    bonds = [
        (0, 1, "1"),
        (0, 2, "1"),
        (0, 3, "1"),
        (0, 4, "1"),
    ]

    assert determine_bond_orders(
        symbols,
        bonds,
        charge=1,
    ) == bonds

def test_bond_order_failure():
    symbols = ["N", "H", "H", "H", "H"]

    bonds = [
        (0, 1, "1"),
        (0, 2, "1"),
        (0, 3, "1"),
        (0, 4, "1"),
    ]

    with pytest.warns(RuntimeWarning):
        result = determine_bond_orders(
            symbols,
            bonds,
            charge=0,
        )

    assert result == bonds

def test_explicit_bond_order_priority(tmp_path):
    symbols = ["C", "C"]

    coordinates = np.array([
        [0.0, 0.0, 0.0],
        [1.34, 0.0, 0.0],
    ])

    filename = tmp_path / "molecule.bonds"
    filename.write_text("1 2 dashed\n")

    result = get_connectivity(
        symbols,
        coordinates,
        filename=filename,
        bond_orders=True,
    )

    assert result == [(0, 1, "dashed")]
