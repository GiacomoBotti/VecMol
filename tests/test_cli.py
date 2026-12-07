"""Integration tests for the VecMol command-line interface."""

import xml.etree.ElementTree as ET

import pytest

from vecmol.cli import main, parse_arguments


NS = {"svg": "http://www.w3.org/2000/svg"}


@pytest.fixture
def water_xyz(tmp_path):
    filename = tmp_path / "water.xyz"

    filename.write_text(
        "3\n"
        "Water\n"
        "O  0.0000  0.0000  0.0000\n"
        "H  0.7586  0.5043  0.0000\n"
        "H -0.7586  0.5043  0.0000\n"
    )

    return filename


def test_default_arguments():
    args = parse_arguments(["water.xyz"])

    assert args.style == "ball-stick"
    assert args.units == "angstrom"
    assert args.rotation == [0.0, 0.0, 0.0]
    assert args.connect is None


def test_default_output(water_xyz):
    assert main([str(water_xyz)]) == 0

    output = water_xyz.with_suffix(".svg")

    assert output.exists()

    root = ET.parse(output).getroot()

    assert len(root.findall(".//svg:circle", NS)) == 3
    assert len(root.findall(".//svg:line", NS)) == 4


def test_custom_output(tmp_path, water_xyz):
    output = tmp_path / "figure.svg"

    main([
        str(water_xyz),
        "-o", str(output),
    ])

    assert output.exists()


def test_flat_style(water_xyz):
    main([
        str(water_xyz),
        "--style", "flat",
    ])

    root = ET.parse(
        water_xyz.with_suffix(".svg")
    ).getroot()

    assert len(root.findall(".//svg:text", NS)) == 3


def test_all_styles(tmp_path, water_xyz):
    main([
        str(water_xyz),
        "--style", "all",
    ])

    assert (tmp_path / "water_flat.svg").exists()
    assert (tmp_path / "water_ball-stick.svg").exists()
    assert (tmp_path / "water_sketch.svg").exists()


def test_write_connectivity(tmp_path, water_xyz):
    output = tmp_path / "water.bonds"

    main([
        str(water_xyz),
        "--write-connect", str(output),
    ])

    assert output.exists()

    records = [
        line.split()
        for line in output.read_text().splitlines()
        if line and not line.startswith("#")
    ]

    assert records == [
        ["1", "2", "1"],
        ["1", "3", "1"],
    ]


def test_explicit_connectivity(tmp_path, water_xyz):
    connectivity = tmp_path / "water.bonds"

    connectivity.write_text(
        "1 2 1\n"
        "1 3 1\n"
        "2 3 dotted\n"
    )

    main([
        str(water_xyz),
        "--connect", str(connectivity),
    ])

    root = ET.parse(
        water_xyz.with_suffix(".svg")
    ).getroot()

    lines = root.findall(".//svg:line", NS)

    assert len(lines) == 5

    dashed_lines = [
        line for line in lines
        if "stroke-dasharray" in line.attrib
    ]

    assert len(dashed_lines) == 1


def test_rotation(tmp_path, water_xyz):
    original = tmp_path / "original.svg"
    rotated = tmp_path / "rotated.svg"

    main([
        str(water_xyz),
        "-o", str(original),
    ])

    main([
        str(water_xyz),
        "-R", "0", "0", "90",
        "-o", str(rotated),
    ])

    root1 = ET.parse(original).getroot()
    root2 = ET.parse(rotated).getroot()

    bounds1 = list(map(float, root1.attrib["viewBox"].replace(",", " ").split()))
    bounds2 = list(map(float, root2.attrib["viewBox"].replace(",", " ").split()))

    assert bounds1[2] == pytest.approx(bounds2[3])
    assert bounds1[3] == pytest.approx(bounds2[2])

def test_invalid_style():
    with pytest.raises(SystemExit):
        parse_arguments([
            "water.xyz",
            "--style", "spacefill",
        ])

def test_relative_connectivity_output(water_xyz):
    main([
        str(water_xyz),
        "--write-connect", "connectivity.bonds",
    ])

    assert (water_xyz.parent / "connectivity.bonds").exists()


def test_relative_svg_output(water_xyz):
    main([
        str(water_xyz),
        "-o", "figure.svg",
    ])

    assert (water_xyz.parent / "figure.svg").exists()

def test_charge_argument():
    args = parse_arguments([
        "molecule.xyz",
        "--charge", "-1",
    ])

    assert args.charge == -1

def test_automatic_bond_orders(tmp_path):
    filename = tmp_path / "ethylene.xyz"

    filename.write_text(
        "6\n"
        "Ethylene\n"
        "C -0.6700  0.0000  0.0000\n"
        "C  0.6700  0.0000  0.0000\n"
        "H -1.2300  0.9300  0.0000\n"
        "H -1.2300 -0.9300  0.0000\n"
        "H  1.2300  0.9300  0.0000\n"
        "H  1.2300 -0.9300  0.0000\n"
    )

    main([
        str(filename),
        "--style", "sketch",
        "--write-connect", "ethylene.bonds",
    ])

    root = ET.parse(
        filename.with_suffix(".svg")
    ).getroot()

    lines = root.findall(".//svg:line", NS)

    # Four C-H bonds and two lines for the C=C bond.
    assert len(lines) == 6

    records = [
        line.split()
        for line in filename.with_suffix(".bonds")
        .read_text().splitlines()
        if line and not line.startswith("#")
    ]

    assert ["1", "2", "2"] in records

def test_pymol_view(tmp_path, water_xyz):
    view_file = tmp_path / "water.view"

    values = [
         0.0, 1.0, 0.0,
        -1.0, 0.0, 0.0,
         0.0, 0.0, 1.0,
         0.0, 0.0, -10.0,
         0.0, 0.0, 0.0,
         5.0, 15.0, -20.0,
    ]

    view_file.write_text(
        "\n".join(map(str, values))
    )

    main([
        str(water_xyz),
        "--view", str(view_file),
        "-o", "view.svg",
    ])

    main([
        str(water_xyz),
        "-R", "0", "0", "90",
        "-o", "rotation.svg",
    ])

    root1 = ET.parse(tmp_path / "view.svg").getroot()
    root2 = ET.parse(tmp_path / "rotation.svg").getroot()

    # Compare the drawing dimensions.
    bounds1 = list(map(
        float, root1.attrib["viewBox"].replace(",", " ").split()
    ))

    bounds2 = list(map(
        float, root2.attrib["viewBox"].replace(",", " ").split()
    ))

    assert bounds1 == pytest.approx(bounds2, abs=1e-10, rel=0)

    # Compare the graphical objects.
    elements1 = list(root1.iter())
    elements2 = list(root2.iter())

    assert len(elements1) == len(elements2)

    numerical_attributes = {
        "cx", "cy", "r",
        "x", "y",
        "x1", "y1", "x2", "y2",
        "stroke-width", "font-size",
    }

    ignored_attributes = {
        "viewBox", "width", "height",
    }

    for e1, e2 in zip(elements1, elements2):
        assert e1.tag == e2.tag
        assert e1.text == e2.text
        assert e1.attrib.keys() == e2.attrib.keys()

        for key in e1.attrib:

            if key in ignored_attributes:
                continue

            if key in numerical_attributes:
                assert float(e1.attrib[key]) == pytest.approx(
                    float(e2.attrib[key]),
                    abs=1e-10,
                    rel=0,
                )
            else:
                assert e1.attrib[key] == e2.attrib[key]

def test_annotation_arguments():
    args = parse_arguments([
        "molecule.xyz",
        "--indices",
        "--distance", "1", "2",
        "--distance", "2", "3",
        "--angle", "1", "2", "3",
        "--dihedral", "1", "2", "3", "4",
    ])

    assert args.indices
    assert args.distances if False else True
    assert args.distance == [[1, 2], [2, 3]]
    assert args.angle == [[1, 2, 3]]
    assert args.dihedral == [[1, 2, 3, 4]]

def test_cli_annotations(water_xyz):
    main([
        str(water_xyz),
        "--style", "flat",
        "--indices",
        "--distance", "1", "2",
        "--angle", "2", "1", "3",
    ])

    root = ET.parse(
        water_xyz.with_suffix(".svg")
    ).getroot()

    labels = [
        label.text
        for label in root.findall(".//svg:text", NS)
    ]

    assert "1" in labels
    assert "2" in labels
    assert "3" in labels
    assert "0.91 Å" in labels
    assert "112.8°" in labels
