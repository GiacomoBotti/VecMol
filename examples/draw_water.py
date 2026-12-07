"""Generate the first VecMol molecular illustrations."""

from vecmol.geometry import (
    read_xyz,
    center_geometry,
    project_geometry,
)

from vecmol.connectivity import detect_bonds
from vecmol.render import render_svg


symbols, coordinates = read_xyz("examples/water.xyz")

bonds = detect_bonds(symbols, coordinates)

coordinates = center_geometry(coordinates)

projected, depth = project_geometry(coordinates)

for style in ["flat", "ball-stick"]:

    render_svg(
        f"examples/water_{style}.svg",
        symbols,
        projected,
        depth,
        bonds,
        style_name=style,
    )
