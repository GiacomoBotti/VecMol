"""Graphical styles and atomic properties for VecMol."""

from dataclasses import dataclass


# Effective graphical radii derived from the PyMOL style.
# All radii are expressed in angstrom.
ATOM_RADII = {
    "H": 0.1200,
    "C":  0.3060,
    "N":  0.2790,
    "O":  0.2736,
    "F":  0.2646,
    "P":  0.3240,
    "S":  0.3240,
    "Cl": 0.3150,
    "Br": 0.3330,
    "I":  0.3564,
    "Pt": 0.3096,
    "Pd": 0.2934,
    "Au": 0.2988,
    "Cu": 0.2520,
    "Ag": 0.3096,
}

DEFAULT_ATOM_RADIUS = 0.3600


# Element-specific colors.
ATOM_COLORS = {
    "H":  "#fafafa",
    "C":  "#333333",
    "N":  "#0000ff",
    "O": "#ff2211",
    "F":  "#90e050",
    "P":  "#ff8000",
    "S":  "#ffff00",
    "Cl": "#00cc00",
    "Br": "#a62929",
    "I":  "#940094",
    "Pt": "#d0d0e0",
    "Pd": "#b0b0c0",
    "Au": "#ffd123",
    "Cu": "#c88033",
    "Ag": "#c0c0c0",
}

DEFAULT_ATOM_COLOR = "#aaaaaa"


@dataclass(frozen=True)
class Style:
    """Graphical parameters for a molecular representation."""

    name: str

    draw_atoms: bool
    draw_labels: bool
    element_colors: bool
    multiple_bonds: bool

    atom_fill: str = "#ffffff"
    atom_outline: str = "#000000"
    atom_outline_width: float = 0.025

    bond_color: str = "#000000"
    bond_width: float = 0.080
    bond_separation: float = 0.100

    font_family: str = "Helvetica"
    font_size: float = 0.240
    font_color: str = "#000000"

    dash_length: float = 0.100
    dash_gap: float = 0.070

    dot_length: float = 0.020
    dot_gap: float = 0.070

    margin: float = 0.300

    hydrogen_font_scale: float = 0.75
    hydrogen_outline_width: float = 0.025
    hydrogen_bond_width: float = 0.035
    bond_trim: float = 0.50

    index_color: str = "#000000"
    index_outline_width: float = 0.0

BALL_STICK = Style(
    name="ball-stick",
    draw_atoms=True,
    draw_labels=False,
    element_colors=True,
    multiple_bonds=False,
    atom_outline_width=0.0,
    hydrogen_outline_width=0.010,
    index_color="#ffffff",
    index_outline_width=0.008,
)


FLAT = Style(
    name="flat",
    draw_atoms=True,
    draw_labels=True,
    element_colors=False,
    multiple_bonds=False,
)

SKETCH = Style(
    name="sketch",
    draw_atoms=False,
    draw_labels=True,
    element_colors=False,
    multiple_bonds=True,
    bond_width=0.025,
    hydrogen_bond_width=0.025,
    font_size=0.300,
    hydrogen_font_scale=1.0,
    bond_separation=0.075,
)


STYLES = {
    "ball-stick": BALL_STICK,
    "flat": FLAT,
    "sketch": SKETCH,
}


def get_style(name):
    """Return the requested graphical style."""
    if name not in STYLES:
        raise ValueError(f"Unknown graphical style: {name}")

    return STYLES[name]


def atom_radius(symbol):
    """Return the graphical radius of an atom."""
    return ATOM_RADII.get(symbol, DEFAULT_ATOM_RADIUS)


def atom_color(symbol, style):
    """Return the atomic fill color for the requested style."""
    if not style.element_colors:
        return style.atom_fill

    return ATOM_COLORS.get(symbol, DEFAULT_ATOM_COLOR)

@dataclass(frozen=True)
class AnnotationStyle:
    """Graphical parameters for molecular annotations."""

    font_family: str = "Helvetica"
    font_size: float = 0.200

    color: str = "#000000"
    line_width: float = 0.015

    distance_decimals: int = 2
    angle_decimals: int = 1

    label_offset: float = 0.150

    arc_radius: float = 0.400

ANNOTATION_STYLE = AnnotationStyle()

@dataclass(frozen=True)
class ModeStyle:
    """Graphical parameters for normal-mode overlays."""

    displaced_opacity: float = 0.25


MODE_STYLE = ModeStyle()
