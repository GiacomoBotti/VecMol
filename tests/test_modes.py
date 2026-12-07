"""Numerical tests for normal-mode reconstruction."""

import numpy as np
import pytest

from vecmol.modes import (
    read_xyz_movie,
    read_phases,
    reconstruct_mode,
    mode_geometries,
    orient_mode,
)

@pytest.fixture
def harmonic_movie():
    equilibrium = np.array([
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
    ])

    displacement = np.array([
        [-0.1, 0.0, 0.0],
        [0.2, 0.1, 0.0],
    ])

    phases = np.array([
        0.0,
        np.pi / 2.0,
        np.pi,
        3.0 * np.pi / 2.0,
    ])

    frames = (
        equilibrium[None, :, :]
        + np.sin(phases)[:, None, None]
        * displacement[None, :, :]
    )

    return equilibrium, displacement, phases, frames


def test_read_xyz_movie(tmp_path):
    filename = tmp_path / "mode.xyz"

    filename.write_text(
        "2\n"
        "phase=0.0\n"
        "H 0.0 0.0 0.0\n"
        "H 1.0 0.0 0.0\n"
        "2\n"
        "phase=1.5707963267948966\n"
        "H -0.1 0.0 0.0\n"
        "H 1.2 0.0 0.0\n"
    )

    symbols, frames, comments = read_xyz_movie(filename)

    assert symbols == ["H", "H"]
    assert frames.shape == (2, 2, 3)

    np.testing.assert_allclose(
        frames[1],
        [[-0.1, 0.0, 0.0], [1.2, 0.0, 0.0]],
    )

    assert len(comments) == 2


def test_read_phases():
    comments = [
        "mode 021 phase=0.000000",
        "mode 021 phase=0.299199",
        "mode 021 phase=0.598399",
    ]

    np.testing.assert_allclose(
        read_phases(comments),
        [0.0, 0.299199, 0.598399],
    )


def test_missing_phase():
    with pytest.raises(ValueError):
        read_phases(["Normal mode 21"])


def test_reconstruct_mode(harmonic_movie):
    equilibrium, displacement, phases, frames = harmonic_movie

    fitted_eq, fitted_disp, error = reconstruct_mode(
        frames, phases
    )

    np.testing.assert_allclose(
        fitted_eq, equilibrium, atol=1e-12
    )

    np.testing.assert_allclose(
        fitted_disp, displacement, atol=1e-12
    )

    assert error < 1e-12


def test_reconstruct_without_zero_phase(harmonic_movie):
    equilibrium, displacement, phases, frames = harmonic_movie

    fitted_eq, fitted_disp, error = reconstruct_mode(
        frames[1:], phases[1:]
    )

    np.testing.assert_allclose(
        fitted_eq, equilibrium, atol=1e-12
    )

    np.testing.assert_allclose(
        fitted_disp, displacement, atol=1e-12
    )

    assert error < 1e-12


def test_invalid_phase_variation(harmonic_movie):
    _, _, _, frames = harmonic_movie

    with pytest.raises(ValueError):
        reconstruct_mode(
            frames,
            np.zeros(len(frames)),
        )


def test_mode_geometries(harmonic_movie):
    equilibrium, displacement, _, _ = harmonic_movie

    negative, reference, positive = mode_geometries(
        equilibrium, displacement
    )

    np.testing.assert_allclose(
        negative,
        [[0.1, 0.0, 0.0], [0.8, -0.1, 0.0]],
    )

    np.testing.assert_allclose(
        positive,
        [[-0.1, 0.0, 0.0], [1.2, 0.1, 0.0]],
    )

    np.testing.assert_allclose(
        reference, equilibrium
    )


def test_mode_scaling(harmonic_movie):
    equilibrium, displacement, _, _ = harmonic_movie

    negative, reference, positive = mode_geometries(
        equilibrium, displacement, scale=2.0
    )

    np.testing.assert_allclose(
        positive - reference,
        2.0 * displacement,
    )

    np.testing.assert_allclose(
        reference - negative,
        2.0 * displacement,
    )


def test_mode_symmetry(harmonic_movie):
    equilibrium, displacement, _, _ = harmonic_movie

    negative, reference, positive = mode_geometries(
        equilibrium, displacement
    )

    np.testing.assert_allclose(
        0.5 * (negative + positive),
        reference,
        atol=1e-12,
    )


def test_inconsistent_atom_order(tmp_path):
    filename = tmp_path / "invalid.xyz"

    filename.write_text(
        "2\n"
        "phase=0.0\n"
        "O 0.0 0.0 0.0\n"
        "H 1.0 0.0 0.0\n"
        "2\n"
        "phase=1.0\n"
        "H 0.0 0.0 0.0\n"
        "O 1.0 0.0 0.0\n"
    )

    with pytest.raises(ValueError):
        read_xyz_movie(filename)

def test_common_mode_translation(harmonic_movie):
    equilibrium, displacement, _, _ = harmonic_movie

    geometries = mode_geometries(
        equilibrium, displacement
    )

    negative, reference, positive = orient_mode(geometries)

    np.testing.assert_allclose(
        reference.mean(axis=0),
        0.0,
        atol=1e-12,
    )

    np.testing.assert_allclose(
        positive - reference,
        displacement,
        atol=1e-12,
    )

    np.testing.assert_allclose(
        reference - negative,
        displacement,
        atol=1e-12,
    )

def test_mode_rotation(harmonic_movie):
    equilibrium, displacement, _, _ = harmonic_movie

    geometries = mode_geometries(
        equilibrium, displacement
    )

    negative, reference, positive = orient_mode(
        geometries,
        angles=(0.0, 0.0, 90.0),
    )

    expected = np.array([
        [0.0, -0.1, 0.0],
        [-0.1, 0.2, 0.0],
    ])

    np.testing.assert_allclose(
        positive - reference,
        expected,
        atol=1e-12,
    )

    np.testing.assert_allclose(
        reference - negative,
        expected,
        atol=1e-12,
    )

def test_mode_pymol_view(harmonic_movie):
    equilibrium, displacement, _, _ = harmonic_movie

    geometries = mode_geometries(
        equilibrium, displacement
    )

    view = np.array([
        [0.0, 1.0, 0.0],
        [-1.0, 0.0, 0.0],
        [0.0, 0.0, 1.0],
    ])

    negative, reference, positive = orient_mode(
        geometries,
        view=view,
    )

    expected = np.array([
        [0.0, -0.1, 0.0],
        [-0.1, 0.2, 0.0],
    ])

    np.testing.assert_allclose(
        positive - reference,
        expected,
        atol=1e-12,
    )
