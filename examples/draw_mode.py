"""Generate normal-mode overlays at different amplitudes."""

from vecmol.modes import (
    read_xyz_movie,
    read_phases,
    reconstruct_mode,
    mode_geometries,
    orient_mode,
)

from vecmol.connectivity import detect_bonds
from vecmol.render import render_mode_overlay


symbols, frames, comments = read_xyz_movie(
    "examples/velocity_mode_021.xyz"
)

phases = read_phases(comments)

equilibrium, displacement, error = reconstruct_mode(
    frames, phases
)

bonds = detect_bonds(symbols, equilibrium)

for scale in [1.0, 2.0, 4.0]:

    geometries = mode_geometries(
        equilibrium,
        displacement,
        scale=scale,
    )

    geometries = orient_mode(geometries)

    filename = f"examples/mode_021_scale_{scale:g}.svg"

    render_mode_overlay(
        filename,
        symbols,
        geometries,
        bonds,
    )

    print(f"Written: {filename}")
