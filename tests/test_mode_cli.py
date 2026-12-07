"""Integration tests for normal-mode overlay rendering."""

import xml.etree.ElementTree as ET

import numpy as np
import pytest

from vecmol.cli import main, parse_arguments


NS = {"svg": "http://www.w3.org/2000/svg"}


@pytest.fixture
def movie(tmp_path):
    """Construct an analytical hydrogen stretching movie."""
    filename = tmp_path / "mode.xyz"

    equilibrium = np.array([
        [-0.37, 0.0, 0.0],
        [0.37, 0.0, 0.0],
    ])

    displacement = np.array([
        [-0.20, 0.0, 0.0],
        [0.20, 0.0, 0.0],
    ])

    phases = [
        0.0,
        np.pi / 2.0,
        np.pi,
        3.0 * np.pi / 2.0,
    ]

    with filename.open("w") as f:

        for phase in phases:

            coordinates = (
                equilibrium
                + np.sin(phase) * displacement
            )

            f.write("2\n")
            f.write(f"phase={phase:.16f}\n")

            for x, y, z in coordinates:
                f.write(
                    f"H {x:.12f} {y:.12f} {z:.12f}\n"
                )

    return filename


def test_overlay_arguments():
    args = parse_arguments([
        "mode.xyz",
        "--mode", "overlay",
    ])

    assert args.mode == "overlay"
    assert args.mode_scale == 1.0
    assert args.style == "ball-stick"


def test_overlay_scale_argument():
    args = parse_arguments([
        "mode.xyz",
        "--mode", "overlay",
        "--mode-scale", "4",
    ])

    assert args.mode_scale == 4.0


@pytest.mark.parametrize(
    "style",
    ["flat", "sketch", "all"],
)
def test_invalid_overlay_style(style):
    with pytest.raises(SystemExit):
        parse_arguments([
            "mode.xyz",
            "--mode", "overlay",
            "--style", style,
        ])


@pytest.mark.parametrize(
    "annotation",
    [
        ["--distance", "1", "2"],
        ["--angle", "1", "2", "3"],
        ["--dihedral", "1", "2", "3", "4"],
    ],
)
def test_invalid_overlay_annotations(annotation):
    with pytest.raises(SystemExit):
        parse_arguments([
            "mode.xyz",
            "--mode", "overlay",
            *annotation,
        ])


@pytest.mark.parametrize(
    "scale",
    ["-1", "nan", "inf"],
)
def test_invalid_overlay_scale(scale):
    with pytest.raises(SystemExit):
        parse_arguments([
            "mode.xyz",
            "--mode", "overlay",
            "--mode-scale", scale,
        ])


def test_scale_without_mode():
    with pytest.raises(SystemExit):
        parse_arguments([
            "mode.xyz",
            "--mode-scale", "2",
        ])


def test_overlay_output(movie):
    assert main([
        str(movie),
        "--mode", "overlay",
    ]) == 0

    output = movie.with_suffix(".svg")

    assert output.exists()

    root = ET.parse(output).getroot()

    groups = root.findall("svg:g", NS)

    assert len(groups) == 3

    assert [group.attrib["id"] for group in groups] == [
        "mode-negative",
        "mode-positive",
        "mode-equilibrium",
    ]


def test_overlay_custom_output(movie):
    main([
        str(movie),
        "--mode", "overlay",
        "-o", "overlay.svg",
    ])

    assert (movie.parent / "overlay.svg").exists()


def test_overlay_diagnostics(movie, capsys):
    main([
        str(movie),
        "--mode", "overlay",
    ])

    output = capsys.readouterr().out

    assert "Normal-mode reconstruction:" in output
    assert "Atoms:  2" in output
    assert "Frames: 4" in output
    assert "RMS error:" in output
    assert "Displacement scale: 1.00" in output


def test_overlay_amplification(movie):
    main([
        str(movie),
        "--mode", "overlay",
        "--mode-scale", "2",
    ])

    root = ET.parse(movie.with_suffix(".svg")).getroot()

    groups = root.findall("svg:g", NS)

    positions = []

    for group in groups:

        circles = group.findall(".//svg:circle", NS)

        positions.append([
            float(circle.attrib["cx"])
            for circle in circles
        ])

    negative, positive, equilibrium = np.array(positions)

    # A displacement of 0.20 A amplified by a factor of two
    # corresponds to 40 SVG units.
    np.testing.assert_allclose(
        positive - equilibrium,
        [-40.0, 40.0],
        atol=1e-10,
    )

    np.testing.assert_allclose(
        negative - equilibrium,
        [40.0, -40.0],
        atol=1e-10,
    )


def test_overlay_rotation(movie):
    main([
        str(movie),
        "--mode", "overlay",
        "-R", "0", "0", "90",
    ])

    root = ET.parse(movie.with_suffix(".svg")).getroot()

    groups = root.findall("svg:g", NS)

    positions = []

    for group in groups:

        circles = group.findall(".//svg:circle", NS)

        positions.append([
            [
                float(circle.attrib["cx"]),
                float(circle.attrib["cy"]),
            ]
            for circle in circles
        ])

    negative, positive, equilibrium = np.array(positions)

    # A 90-degree rotation moves the displacement from x to y.
    # SVG coordinates have an inverted vertical axis.
    expected = np.array([
        [0.0, 20.0],
        [0.0, -20.0],
    ])

    np.testing.assert_allclose(
        positive - equilibrium,
        expected,
        atol=1e-10,
    )


def test_overlay_connectivity_export(movie):
    main([
        str(movie),
        "--mode", "overlay",
        "--write-connect", "mode.bonds",
    ])

    filename = movie.parent / "mode.bonds"

    assert filename.exists()

    records = [
        line.split()
        for line in filename.read_text().splitlines()
        if line and not line.startswith("#")
    ]

    assert records == [["1", "2", "1"]]


def test_overlay_explicit_connectivity(movie):
    filename = movie.parent / "mode.bonds"

    filename.write_text("1 2 dashed\n")

    main([
        str(movie),
        "--mode", "overlay",
        "--connect", str(filename),
    ])

    root = ET.parse(movie.with_suffix(".svg")).getroot()

    lines = root.findall(".//svg:line", NS)

    assert len(lines) == 3

    assert all(
        "stroke-dasharray" in line.attrib
        for line in lines
    )


def test_overlay_indices(movie):
    main([
        str(movie),
        "--mode", "overlay",
        "--indices",
    ])

    root = ET.parse(movie.with_suffix(".svg")).getroot()

    groups = root.findall("svg:g", NS)

    assert groups[0].findall(".//svg:text", NS) == []
    assert groups[1].findall(".//svg:text", NS) == []

    labels = groups[2].findall(".//svg:text", NS)

    assert [label.text for label in labels] == ["1", "2"]
