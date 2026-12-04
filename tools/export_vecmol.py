"""Export molecular geometries and connectivity for VecMol."""

from pathlib import Path

from pymol import cmd


def export_vecmol(selection="all", filename="molecule", state=1):
    """Export geometry, connectivity and viewing orientation."""
    state = int(state)

    model = cmd.get_model(selection, state)
    view = cmd.get_view()

    if not model.atom:
        raise ValueError("The selected molecule contains no atoms.")

    basename = Path(filename)

    xyz_file = basename.with_suffix(".xyz")
    bond_file = basename.with_suffix(".bonds")
    view_file = basename.with_suffix(".view")

    # Export Cartesian coordinates in angstrom.
    with xyz_file.open("w") as f:
        f.write(f"{len(model.atom)}\n")
        f.write("Geometry exported from PyMOL\n")

        for atom in model.atom:
            x, y, z = atom.coord

            f.write(
                f"{atom.symbol:3s}"
                f" {x:16.8f}"
                f" {y:16.8f}"
                f" {z:16.8f}\n"
            )

    # Export connectivity using one-based atom indices.
    bond_types = {
        1: "1",
        2: "2",
        3: "3",
        4: "aromatic",
    }

    bonds = []

    for bond in model.bond:
        i, j = sorted(bond.index)

        if bond.order not in bond_types:
            raise ValueError(
                f"Unsupported PyMOL bond order: {bond.order}"
            )

        order = bond_types[bond.order]
        bonds.append((i + 1, j + 1, order))

    with bond_file.open("w") as f:
        f.write("# Atom1 Atom2 Bond\n")

        for i, j, order in sorted(bonds):
            f.write(f"{i:5d} {j:5d} {order}\n")

    # Export the complete PyMOL viewing transformation.
    with view_file.open("w") as f:
        f.write("# PyMOL viewing transformation\n")

        for value in view:
            f.write(f"{value:.12f}\n")

    print(f"Written: {xyz_file}")
    print(f"Written: {bond_file}")
    print(f"Written: {view_file}")


cmd.extend("export_vecmol", export_vecmol)
