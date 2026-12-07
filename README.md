# VecMol

<p align="center">
  <img src="docs/_static/figures/vecmol_banner.svg" alt="VecMol — Vector molecular graphics" width="100%">
</p>

[![Tests](https://github.com/GiacomoBotti/VecMol/actions/workflows/tests.yml/badge.svg)](https://github.com/GiacomoBotti/VecMol/actions/workflows/tests.yml)
![Python](https://img.shields.io/badge/python-3.10%2B-blue)
![Version](https://img.shields.io/badge/version-0.1.0-blue)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

**Vector molecular illustrations for computational chemistry**

VecMol is a lightweight Python program for generating editable molecular illustrations in Scalable Vector Graphics (SVG) format from Cartesian geometries. It is designed for the preparation of scientific figures, manuscripts and presentations.

VecMol complements molecular visualization programs such as PyMOL and vector graphics editors such as Inkscape. All molecular objects, bonds, labels and annotations are native SVG elements rather than embedded raster images.

<p align="center">
  <img src="docs/_static/figures/malonaldehyde_ball-stick.svg" width="30%">
  <img src="docs/_static/figures/malonaldehyde_flat.svg" width="30%">
  <img src="docs/_static/figures/malonaldehyde_sketch.svg" width="30%">
</p>

## Features

- Native, editable SVG output.
- Ball-and-stick, flat and chemical sketch representations.
- XYZ input in angstrom or bohr.
- Automatic molecular connectivity based on covalent radii.
- Automatic formal bond-order determination using RDKit.
- Explicit connectivity, including dashed and dotted connections.
- Cartesian rotations and orthographic projection.
- PyMOL geometry, connectivity and orientation import.
- Atom indices, distances, bond angles and dihedral angles.
- Normal-mode visualization from Cartesian XYZ movies.
- Automatic figure dimensions.
- No external rendering engine or LaTeX installation required.

## Installation

VecMol requires Python 3.10 or later. The recommended Conda environment uses Python 3.11.

From the repository root, create and activate the environment:

```bash
conda env create -f environment.yml
conda activate vecmol
```

Install VecMol:

```bash
pip install -e .
```

The editable installation makes the `vecmol` command available within the active environment and allows modifications to the source code without reinstalling the package.

Alternatively, VecMol can be installed in an existing Python environment:

```bash
pip install .
```

The runtime dependencies are NumPy, RDKit and svgwrite.

Verify the installation:

```bash
vecmol --help
```

## Quick start

Generate a molecular illustration from an XYZ geometry:

```bash
vecmol examples/water.xyz
```

The resulting figure is saved as `examples/water.svg`.

By default, VecMol uses the ball-and-stick representation and assumes that the Cartesian coordinates are expressed in angstrom.

For geometries expressed in bohr:

```bash
vecmol molecule.xyz --units bohr
```

For multi-frame XYZ files, static rendering uses the first geometry.

## Molecular representations

VecMol provides three molecular representations.

### Ball-and-stick

The default representation uses element-specific colors and atomic radii, with black bonds and depth-aware ordering of graphical objects. Hydrogen atoms are represented by smaller circles and thinner covalent bonds.

```bash
vecmol examples/malonaldehyde.xyz --style ball-stick
```

<p align="center">
  <img src="docs/_static/figures/malonaldehyde_ball-stick.svg" width="45%">
</p>

### Flat

The flat representation uses white atomic circles with black outlines and explicit element symbols. It is intended for black-and-white molecular illustrations and geometric diagrams.

```bash
vecmol examples/malonaldehyde.xyz --style flat
```

<p align="center">
  <img src="docs/_static/figures/malonaldehyde_flat.svg" width="45%">
</p>

### Chemical sketch

The chemical sketch representation uses explicit element symbols without atomic circles. Single, double, triple and aromatic bonds are represented by distinct graphical elements.

```bash
vecmol examples/malonaldehyde.xyz --style sketch
```

<p align="center">
  <img src="docs/_static/figures/malonaldehyde_sketch.svg" width="45%">
</p>

The sketch preserves the projected Cartesian geometry rather than generating an idealized two-dimensional chemical structure. A suitable molecular orientation should therefore be selected before rendering.

### Generate all representations

```bash
vecmol examples/malonaldehyde.xyz --style all
```

This produces:

```text
malonaldehyde_ball-stick.svg
malonaldehyde_flat.svg
malonaldehyde_sketch.svg
```

## Molecular orientation

VecMol uses orthographic projection onto the xy plane. The molecular geometry is centered before rotation and projection.

Cartesian rotations are specified in degrees around the x, y and z axes, in that order:

```bash
vecmol examples/malonaldehyde.xyz -R 30 45 0
```

The rotation affects the graphical representation but does not modify the input geometry.

### PyMOL integration

Molecular orientations can also be selected interactively in PyMOL and transferred to VecMol.

Load the supplied PyMOL extension from the PyMOL command line:

```text
run /path/to/VecMol/tools/export_vecmol.py
```

Orient the molecule as desired and export the selected molecular object:

```text
export_vecmol all, molecule
```

The extension generates three files:

| File | Contents |
|---|---|
| `molecule.xyz` | Cartesian coordinates |
| `molecule.bonds` | Molecular connectivity and bond orders |
| `molecule.view` | PyMOL viewing transformation |

The optional third argument specifies the molecular state to export. The default is state 1.

```text
export_vecmol all, molecule, 1
```

The exported files can be used directly by VecMol:

```bash
vecmol molecule.xyz \
    --connect molecule.bonds \
    --view molecule.view
```

An example PyMOL orientation is provided:

```bash
vecmol examples/malonaldehyde.xyz \
    --connect examples/malonaldehyde_hbond.bonds \
    --view examples/malonaldehyde.view
```

Additional Cartesian rotations can be applied after importing the PyMOL orientation:

```bash
vecmol molecule.xyz --view molecule.view -R 0 0 90
```

The exporter can also be loaded automatically through the PyMOL startup configuration.

PyMOL and VecMol do not need to share the same Python environment. The exporter uses only the PyMOL API and the Python standard library.

## Molecular connectivity

### Automatic connectivity

By default, VecMol determines molecular connectivity from interatomic distances and element-specific covalent radii.

For the chemical sketch representation, RDKit is used to determine formal bond orders from the molecular connectivity and total molecular charge.

```bash
vecmol examples/ethylene.xyz --style sketch
```

For charged molecules, specify the total molecular charge:

```bash
vecmol molecule.xyz --style sketch --charge -1
```

If automatic bond-order determination fails, VecMol issues a warning and retains single bonds.

Formal bond orders are used only in the chemical sketch representation. Ball-and-stick and flat representations display covalent connections as single graphical bonds.

### Explicit connectivity

Automatic connectivity may be unsuitable for transition states, stretched bonds, noncovalent complexes and unconventional molecular structures.

An explicit connectivity file can be supplied using `--connect`:

```bash
vecmol examples/ethylene.xyz \
    --connect examples/ethylene.bonds \
    --style sketch
```

The connectivity file contains three columns:

```text
# Atom1 Atom2 Bond
1 2 2
1 3 1
1 4 1
2 5 1
2 6 1
```

Atom indices are one-based and follow the order of the atoms in the XYZ file.

Supported connection types are:

| Type | Description |
|---|---|
| `1` | Single bond |
| `2` | Double bond |
| `3` | Triple bond |
| `aromatic` | Aromatic bond |
| `dashed` | Dashed connection |
| `dotted` | Dotted connection |

Explicit connectivity replaces automatic connectivity and takes precedence over RDKit bond-order determination.

Dashed and dotted connections can be used to represent hydrogen bonds, partial bonds or other interatomic interactions.

### Export connectivity

Automatically determined connectivity can be written to a text file:

```bash
vecmol examples/malonaldehyde.xyz \
    --style sketch \
    --write-connect malonaldehyde_auto.bonds
```

The resulting file can be edited manually and supplied to subsequent VecMol calculations.

This workflow is particularly useful when preparing illustrations of transition states or noncovalent complexes.

PyMOL-exported connectivity can also be used directly. However, PyMOL may assign single bonds when reading XYZ files. In this case, automatic RDKit bond-order determination or manual modification of the connectivity file may be preferable for chemical sketches.

## Geometric annotations

VecMol supports atom indices, interatomic distances, bond angles and signed dihedral angles.

All numerical quantities are calculated from the original three-dimensional Cartesian coordinates, independently of the molecular orientation and projection.

### Atom indices

```bash
vecmol examples/malonaldehyde.xyz --indices
```

In the ball-and-stick representation, atom indices are displayed as white numbers with a black contour. In the flat representation, they replace the element symbols.

Atom indices are not displayed in the chemical sketch representation.

### Interatomic distances

```bash
vecmol examples/malonaldehyde.xyz \
    --style flat \
    --distance 4 6
```

Distances are displayed in angstrom with two decimal places.

Distance annotations do not introduce additional graphical connections. Dashed or dotted connections can be specified independently through the connectivity file.

### Bond angles

```bash
vecmol examples/malonaldehyde.xyz \
    --style flat \
    --angle 4 1 2
```

The second atom defines the vertex of the angle. The numerical value corresponds to the physical three-dimensional angle, while the graphical arc follows the projected molecular geometry.

### Dihedral angles

```bash
vecmol examples/malonaldehyde.xyz \
    --style flat \
    --dihedral 4 1 2 3
```

Dihedral angles are signed and displayed in degrees.

### Combined annotations

Multiple annotations can be specified in a single command:

```bash
vecmol examples/malonaldehyde.xyz \
    --connect examples/malonaldehyde_hbond.bonds \
    --style flat \
    --distance 4 6 \
    --distance 4 5 \
    --angle 4 1 2
```

### Graphical refinement in Inkscape

VecMol generates the molecular representation and the requested geometric annotations. All graphical elements remain editable in Inkscape, allowing the user to refine label positions, angular arcs, line styles and overall composition.

The following figures compare the direct VecMol output with the final illustration after manual refinement in Inkscape.

<p align="center">
  <img src="docs/_static/figures/malonaldehyde_annotated_raw.svg" width="45%">
  <img src="docs/_static/figures/malonaldehyde_annotated.svg" width="45%">
</p>

<p align="center">
  <em>Left: direct VecMol output. Right: figure refined in Inkscape.</em>
</p>

## Normal-mode visualization

VecMol can generate static illustrations of vibrational normal modes from multi-frame Cartesian XYZ movies, such as those generated by Dragonball.

The XYZ movie must contain the normal-mode phase in radians in the comment line of each frame:

```text
mode 021 freq(cm^-1)=3225.232024 frame=2/21 phase=0.299199
```

VecMol reconstructs the equilibrium geometry and Cartesian displacement vectors by fitting the movie to a sinusoidal displacement. No Hessian matrix, atomic masses or normal-mode eigenvector files are required.

The resulting illustration contains three superimposed molecular configurations:

- Maximum negative displacement, with 25% opacity.
- Maximum positive displacement, with 25% opacity.
- Equilibrium geometry, with 100% opacity.

Each molecular configuration is stored as an independent SVG group.

### Generate a normal-mode overlay

```bash
vecmol examples/velocity_mode_021.xyz --mode overlay
```

The original displacement amplitude of the XYZ movie is preserved by default.

The displacement amplitude can be amplified for graphical purposes:

```bash
vecmol examples/velocity_mode_021.xyz \
    --mode overlay \
    --mode-scale 4
```

For out-of-plane vibrations, an appropriate molecular orientation should be selected:

```bash
vecmol examples/velocity_mode_002.xyz \
    --mode overlay \
    --mode-scale 4 \
    -R 30 0 0
```

<p align="center">
  <img src="docs/_static/figures/mode_002.svg" width="45%">
  <img src="docs/_static/figures/mode_021.svg" width="45%">
</p>

<p align="center">
  <em>Left: out-of-plane bending. Right: C–H stretching. Both displacement amplitudes are amplified by a factor of four.</em>
</p>

All configurations undergo the same translation, rotation and projection. Molecular connectivity is determined from the equilibrium geometry and retained for the displaced configurations.

Normal-mode overlays are available exclusively in the ball-and-stick representation. Geometric annotations are not supported, but atom indices can be displayed on the equilibrium geometry.

VecMol reports the number of atoms, number of frames, RMS reconstruction error and displacement scale.

```text
Normal-mode reconstruction:
  Atoms:  9
  Frames: 21
  RMS error: 4.657e-09 A
  Displacement scale: 4.00

Written: examples/velocity_mode_021.svg
```

The reconstruction error provides a numerical indication of how closely the input movie follows the assumed sinusoidal displacement.

## Output files

By default, SVG files are generated in the input geometry directory.

```bash
vecmol examples/water.xyz
```

Output:

```text
examples/water.svg
```

A custom filename can be specified:

```bash
vecmol examples/water.xyz -o figure.svg
```

Output:

```text
examples/figure.svg
```

An explicit directory path is respected:

```bash
vecmol examples/water.xyz -o docs/_static/figures/water.svg
```

The same convention applies to exported connectivity files.

Existing output files with identical names are overwritten.

## Command-line reference

| Argument | Description | Default |
|---|---|---|
| `geometry` | Input XYZ geometry or normal-mode movie | Required |
| `-o`, `--output` | Output SVG filename | Input basename |
| `--style` | `ball-stick`, `flat`, `sketch`, `all` | `ball-stick` |
| `-R`, `--rotation` | Cartesian rotation angles RX RY RZ | `0 0 0` |
| `--view` | PyMOL viewing transformation file | None |
| `--units` | `angstrom` or `bohr` | `angstrom` |
| `--connect` | Explicit connectivity file | None |
| `--write-connect` | Export connectivity to a file | None |
| `--charge` | Total molecular charge for bond-order determination | `0` |
| `--indices` | Display atom indices | Disabled |
| `--distance I J` | Annotate an interatomic distance | None |
| `--angle I J K` | Annotate a bond angle | None |
| `--dihedral I J K L` | Annotate a signed dihedral angle | None |
| `--mode overlay` | Generate a normal-mode overlay | Disabled |
| `--mode-scale` | Normal-mode displacement amplification | `1.0` |
| `-h`, `--help` | Display command-line help | |

The distance, angle and dihedral arguments can be repeated to generate multiple annotations.

## Examples

The `examples/` directory contains input files demonstrating the main functionalities of VecMol.

| Example | Functionality |
|---|---|
| `water.xyz` | Basic molecular rendering |
| `ethylene.xyz` | Automatic bond-order determination |
| `ethylene.bonds` | Explicit bond orders |
| `malonaldehyde.xyz` | Molecular representations and annotations |
| `malonaldehyde.bonds` | PyMOL-exported connectivity |
| `malonaldehyde_hbond.bonds` | Explicit hydrogen bonding |
| `malonaldehyde.view` | PyMOL orientation |
| `velocity_mode_002.xyz` | Out-of-plane vibrational motion |
| `velocity_mode_021.xyz` | Localized C–H stretching |

## Testing

VecMol is developed using numerical, structural and integration tests implemented with pytest.

Run the complete regression suite from the repository root:

```bash
python -m pytest -q
```

The tests cover Cartesian geometry operations, connectivity, bond-order determination, SVG structure, molecular orientation, geometric annotations, normal-mode reconstruction and command-line integration.

## Scope and limitations

VecMol is a molecular illustration tool rather than an interactive molecular viewer or a general-purpose chemical drawing program.

- Molecular geometries are represented using orthographic projection.
- Ball-and-stick rendering uses approximate depth ordering rather than analytical three-dimensional occlusion.
- Automatic connectivity and formal bond-order determination may require manual correction for unconventional molecular structures.
- Chemical sketches preserve the projected Cartesian geometry.
- Annotation placement may require manual refinement in Inkscape.
- Normal-mode reconstruction requires XYZ movies with explicit phase metadata and sinusoidal Cartesian displacements.

These choices keep the implementation lightweight and the resulting molecular illustrations fully editable.

## License

VecMol is distributed under the MIT License. See [LICENSE](LICENSE) for details.

## Citation

If you use VecMol in your research, please cite this software using the citation information provided in [CITATION.cff](CITATION.cff).
