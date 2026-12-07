"""Command-line interface for VecMol."""

import argparse
import math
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

from .modes import (
    read_xyz_movie,
    read_phases,
    reconstruct_mode,
    mode_geometries,
    orient_mode,
)

from .render import (
    render_svg,
    render_mode_overlay,
)


def parse_arguments(argv=None):
    """Parse and validate command-line arguments."""
    parser = argparse.ArgumentParser(
        prog="vecmol",
        description="Generate editable vector molecular illustrations.",
    )

    parser.add_argument(
        "geometry",
        type=Path,
        help="Input XYZ geometry or normal-mode movie.",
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
        "--view",
        type=Path,
        default=None,
        help="PyMOL viewing transformation file.",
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

    parser.add_argument(
        "--mode",
        choices=["overlay"],
        default=None,
        help="Normal-mode representation.",
    )

    parser.add_argument(
        "--mode-scale",
        type=float,
        default=None,
        help="Normal-mode displacement scale (default: 1.0).",
    )

    args = parser.parse_args(argv)

    # Validate normal-mode arguments.
    if args.mode is not None:

        if args.style != "ball-stick":
            parser.error(
                "Normal-mode overlays require --style ball-stick."
            )

        if args.distance or args.angle or args.dihedral:
            parser.error(
                "Geometric annotations are not supported "
                "in normal-mode overlays."
            )

        if args.mode_scale is None:
            args.mode_scale = 1.0

        if (
            not math.isfinite(args.mode_scale)
            or args.mode_scale < 0.0
        ):
            parser.error(
                "--mode-scale must be finite and non-negative."
            )

    elif args.mode_scale is not None:
        parser.error("--mode-scale requires --mode overlay.")

    return args


def output_path(geometry, filename, suffix):
    """Resolve an output path relative to the input geometry."""
    if filename is None:
        return geometry.with_suffix(suffix)

    if filename.parent == Path("."):
        return geometry.parent / filename

    return filename


def export_connectivity(args, bonds):
    """Export molecular connectivity when requested."""
    if args.write_connect is None:
        return

    filename = output_path(
        args.geometry,
        args.write_connect,
        ".bonds",
    )

    write_connectivity(filename, bonds)

    print(f"Written: {filename}")


def render_static(args):
    """Generate static molecular illustrations."""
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

    export_connectivity(args, bonds)

    # Center and orient the molecular geometry.
    centered = center_geometry(coordinates)

    if args.view is not None:
        rotation = read_view(args.view)
        centered = apply_view(centered, rotation)

    rotated = rotate_geometry(centered, args.rotation)

    projected, depth = project_geometry(rotated)

    output = output_path(
        args.geometry,
        args.output,
        ".svg",
    )

    # Generate the requested illustrations.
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


def render_overlay(args):
    """Generate a normal-mode overlay from an XYZ movie."""
    symbols, frames, comments = read_xyz_movie(
        args.geometry,
        units=args.units,
    )

    phases = read_phases(comments)

    equilibrium, displacement, error = reconstruct_mode(
        frames,
        phases,
    )

    print("Normal-mode reconstruction:")
    print(f"  Atoms:  {len(symbols)}")
    print(f"  Frames: {len(frames)}")
    print(f"  RMS error: {error:.3e} A")
    print(f"  Displacement scale: {args.mode_scale:.2f}")
    print()

    # Determine connectivity from the equilibrium geometry.
    bonds = get_connectivity(
        symbols,
        equilibrium,
        filename=args.connect,
    )

    export_connectivity(args, bonds)

    # Construct displaced molecular geometries.
    geometries = mode_geometries(
        equilibrium,
        displacement,
        scale=args.mode_scale,
    )

    # Read the optional PyMOL orientation.
    view = None

    if args.view is not None:
        view = read_view(args.view)

    # Apply a common transformation to all configurations.
    geometries = orient_mode(
        geometries,
        angles=args.rotation,
        view=view,
    )

    filename = output_path(
        args.geometry,
        args.output,
        ".svg",
    )

    render_mode_overlay(
        filename,
        symbols,
        geometries,
        bonds,
        indices=args.indices,
    )

    print(f"Written: {filename}")


def main(argv=None):
    """Generate molecular illustrations."""
    args = parse_arguments(argv)

    if args.mode == "overlay":
        render_overlay(args)
    else:
        render_static(args)

    return 0
