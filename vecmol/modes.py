"""Normal-mode reconstruction from Cartesian XYZ movies."""

import re
from pathlib import Path

import numpy as np

from .geometry import BOHR_TO_ANGSTROM

from .geometry import (
    apply_view,
    rotate_geometry,
)


def read_xyz_movie(filename, units="angstrom"):
    """Read a multi-frame XYZ movie."""
    lines = Path(filename).read_text().splitlines()

    symbols = None
    frames = []
    comments = []

    offset = 0

    while offset < len(lines):

        if not lines[offset].strip():
            offset += 1
            continue

        natoms = int(lines[offset])

        if natoms < 1 or offset + natoms + 2 > len(lines):
            raise ValueError("Invalid XYZ movie frame.")

        comment = lines[offset + 1]

        frame_symbols = []
        coordinates = []

        for line in lines[offset + 2:offset + natoms + 2]:

            fields = line.split()

            if len(fields) < 4:
                raise ValueError("Invalid XYZ movie record.")

            frame_symbols.append(fields[0])
            coordinates.append([
                float(x) for x in fields[1:4]
            ])

        if symbols is None:
            symbols = frame_symbols

        elif frame_symbols != symbols:
            raise ValueError("Inconsistent XYZ movie atom ordering.")

        frames.append(coordinates)
        comments.append(comment)

        offset += natoms + 2

    if len(frames) < 2:
        raise ValueError("At least two XYZ frames are required.")

    frames = np.asarray(frames, dtype=float)

    if not np.all(np.isfinite(frames)):
        raise ValueError("Non-finite XYZ movie coordinates.")

    if units == "bohr":
        frames *= BOHR_TO_ANGSTROM

    elif units != "angstrom":
        raise ValueError(f"Unknown coordinate units: {units}")

    return symbols, frames, comments


def read_phases(comments):
    """Extract normal-mode phases from XYZ comment lines."""
    phases = []

    for comment in comments:

        match = re.search(
            r"\bphase\s*=\s*(\S+)",
            comment,
        )

        if match is None:
            raise ValueError("Missing normal-mode phase.")

        phases.append(float(match.group(1)))

    phases = np.asarray(phases, dtype=float)

    if not np.all(np.isfinite(phases)):
        raise ValueError("Non-finite normal-mode phases.")

    return phases


def reconstruct_mode(frames, phases):
    """Fit equilibrium geometry and Cartesian mode displacements."""
    frames = np.asarray(frames, dtype=float)
    phases = np.asarray(phases, dtype=float)

    if frames.ndim != 3 or frames.shape[2] != 3:
        raise ValueError("Invalid XYZ movie dimensions.")

    nframes, natoms, _ = frames.shape

    if nframes < 2 or natoms < 1:
        raise ValueError("Insufficient XYZ movie data.")

    if phases.shape != (nframes,):
        raise ValueError("Inconsistent number of phases.")

    if not np.all(np.isfinite(frames)):
        raise ValueError("Non-finite XYZ movie coordinates.")

    if not np.all(np.isfinite(phases)):
        raise ValueError("Non-finite normal-mode phases.")

    # Construct the least-squares design matrix.
    design = np.column_stack([
        np.ones(nframes),
        np.sin(phases),
    ])

    if np.linalg.matrix_rank(design) < 2:
        raise ValueError("Insufficient phase variation.")

    # Fit all Cartesian coordinates simultaneously.
    data = frames.reshape(nframes, 3 * natoms)

    coefficients, _, _, _ = np.linalg.lstsq(
        design,
        data,
        rcond=None,
    )

    equilibrium = coefficients[0].reshape(natoms, 3)
    displacement = coefficients[1].reshape(natoms, 3)

    # Calculate the reconstruction error.
    reconstructed = design @ coefficients

    residual = reconstructed - data

    rms_error = np.sqrt(np.mean(residual**2))

    return equilibrium, displacement, rms_error


def mode_geometries(equilibrium, displacement, scale=1.0):
    """Construct negative, equilibrium and positive geometries."""
    equilibrium = np.asarray(equilibrium, dtype=float)
    displacement = np.asarray(displacement, dtype=float)

    if equilibrium.shape != displacement.shape:
        raise ValueError("Inconsistent displacement dimensions.")

    if equilibrium.ndim != 2 or equilibrium.shape[1] != 3:
        raise ValueError("Invalid Cartesian geometry dimensions.")

    if not np.all(np.isfinite(equilibrium)):
        raise ValueError("Non-finite equilibrium coordinates.")

    if not np.all(np.isfinite(displacement)):
        raise ValueError("Non-finite displacement coordinates.")

    if not np.isfinite(scale) or scale < 0.0:
        raise ValueError("Invalid normal-mode scale.")

    negative = equilibrium - scale * displacement
    positive = equilibrium + scale * displacement

    return negative, equilibrium.copy(), positive

def orient_mode(geometries, angles=(0.0, 0.0, 0.0), view=None):
    """Apply a common translation and rotation to mode geometries."""
    negative, equilibrium, positive = geometries

    center = np.mean(equilibrium, axis=0)

    oriented = []

    for geometry in (negative, equilibrium, positive):

        coordinates = geometry - center

        if view is not None:
            coordinates = apply_view(coordinates, view)

        coordinates = rotate_geometry(coordinates, angles)

        oriented.append(coordinates)

    return tuple(oriented)
