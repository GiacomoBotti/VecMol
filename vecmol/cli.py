"""Command-line interface for VecMol."""

import argparse
from pathlib import Path

from .geometry import (
    read_xyz,
    center_geometry,
    rotate_geometry,
    project_geometry,
    read_view,
    apply_view,
)

from .connectivity import (
    get_connectivity,
    write_connectivity,
)

from .render import render_svg

def parse_arguments(argv=None):
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        prog="vecmol",
        description="Generate editable vector molecular illustrations.",
    )

    parser.add_argument(
        "geometry",
        type=Path,
        help="Input XYZ geometry.",
    )

    parser.add_argument(
        "-o", "--output",
        type=Path,
        default=None,
        help="Output SVG filename.",
    )

    parser.add_argument(
        "--style",
        choices=["ball-stick", "flat", "sketch", "all"],
        default="ball-stick",
        help="Molecular representation (default: ball-stick).",
    )

    parser.add_argument(
        "-R", "--rotation",
        nargs=3,
        type=float,
        metavar=("RX", "RY", "RZ"),
        default=[0.0, 0.0, 0.0],
        help="Cartesian rotation angles in degrees.",
    )

    parser.add_argument(
        "--units",
        choices=["angstrom", "bohr"],
        default="angstrom",
        help="Input coordinate units (default: angstrom).",
    )

    parser.add_argument(
        "--connect",
        type=Path,
        default=None,
        help="Explicit molecular connectivity file.",
    )

    parser.add_argument(
        "--write-connect",
        type=Path,
        default=None,
        help="Write molecular connectivity to a file.",
    )

    parser.add_argument(
        "--charge",
        type=int,
        default=0,
        help="Total molecular charge (default: 0).",
    )

    parser.add_argument(
        "--view",
        type=Path,
        default=None,
        help="PyMOL viewing transformation file.",
    )

    parser.add_argument(
        "--indices",
        action="store_true",
        help="Display atom indices in geometric representations.",
    )

    parser.add_argument(
        "--distance",
        nargs=2,
        type=int,
        action="append",
        default=[],
        metavar=("I", "J"),
        help="Annotate an interatomic distance.",
    )

    parser.add_argument(
        "--angle",
        nargs=3,
        type=int,
        action="append",
        default=[],
        metavar=("I", "J", "K"),
        help="Annotate a bond angle.",
    )

    parser.add_argument(
        "--dihedral",
        nargs=4,
        type=int,
        action="append",
        default=[],
        metavar=("I", "J", "K", "L"),
        help="Annotate a signed dihedral angle.",
    )

    return parser.parse_args(argv)

def main(argv=None):
    """Generate molecular illustrations."""
    args = parse_arguments(argv)

    # Read the original Cartesian geometry.
    symbols, coordinates = read_xyz(
        args.geometry,
        units=args.units,
    )

    # Determine the requested representations.
    if args.style == "all":
        styles = ["ball-stick", "flat", "sketch"]
    else:
        styles = [args.style]

    # Determine molecular connectivity.
    bonds = get_connectivity(
        symbols,
        coordinates,
        filename=args.connect,
        bond_orders="sketch" in styles,
        charge=args.charge,
    )

    # Export molecular connectivity.
    if args.write_connect is not None:
        filename = args.write_connect

        if filename.parent == Path("."):
            filename = args.geometry.parent / filename

        write_connectivity(filename, bonds)
        print(f"Written: {filename}")

    # Center and orient the molecular geometry.
    centered = center_geometry(coordinates)

    if args.view is not None:
        rotation = read_view(args.view)
        centered = apply_view(centered, rotation)

    rotated = rotate_geometry(centered, args.rotation)

    projected, depth = project_geometry(rotated)

    # Determine output filename.
    output = args.output

    if output is None:
        output = args.geometry.with_suffix(".svg")

    elif output.parent == Path("."):
        output = args.geometry.parent / output

    # Generate SVG illustrations.
    for style in styles:

        if len(styles) > 1:
            filename = output.with_name(
                f"{output.stem}_{style}.svg"
            )
        else:
            filename = output

        render_svg(
            filename,
            symbols,
            projected,
            depth,
            bonds,
            style_name=style,
            cartesian=coordinates,
            indices=args.indices,
            distances=args.distance,
            angles=args.angle,
            dihedrals=args.dihedral,
        )

        print(f"Written: {filename}")

    return 0
