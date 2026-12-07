"""Generate normal-mode overlays at different amplitudes."""

import sys
from pathlib import Path

from vecmol.modes import (
    read_xyz_movie,
    read_phases,
    reconstruct_mode,
    mode_geometries,
    orient_mode,
)

from vecmol.connectivity import detect_bonds
from vecmol.render import render_mode_overlay


filename = Path(sys.argv[1])

symbols, frames, comments = read_xyz_movie(filename)

phases = read_phases(comments)

equilibrium, displacement, error = reconstruct_mode(
    frames, phases
)

bonds = detect_bonds(symbols, equilibrium)

print(f"RMS reconstruction error: {error:.6e} A")

for angle in [0, 30, 60, 90]:

    for scale in [1.0, 2.0, 4.0]:

        geometries = mode_geometries(
            equilibrium,
            displacement,
            scale=scale,
        )

        geometries = orient_mode(
            geometries,
            angles=(angle, 0.0, 0.0),
        )

        output = filename.with_name(
            f"{filename.stem}_rx{angle}_scale{scale:g}.svg"
        )

        render_mode_overlay(
            output,
            symbols,
            geometries,
            bonds,
        )

        print(f"Written: {output}")
