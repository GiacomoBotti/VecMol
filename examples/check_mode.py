"""Check the reconstruction of a Dragonball normal mode."""

import numpy as np

from vecmol.modes import (
    read_xyz_movie,
    read_phases,
    reconstruct_mode,
)


symbols, frames, comments = read_xyz_movie(
    "examples/velocity_mode_021.xyz"
)

phases = read_phases(comments)

equilibrium, displacement, error = reconstruct_mode(
    frames, phases
)

magnitudes = np.linalg.norm(displacement, axis=1)

print(f"Atoms:  {len(symbols)}")
print(f"Frames: {len(frames)}")
print(f"RMS reconstruction error: {error:.6e} A")

print()
print(" Atom  Element    Displacement (A)")

for i, (symbol, magnitude) in enumerate(
    zip(symbols, magnitudes), start=1
):
    print(f"{i:5d} {symbol:>8s} {magnitude:18.8f}")
