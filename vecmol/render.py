"""SVG rendering of molecular geometries."""

from pathlib import Path

import numpy as np
import svgwrite

from .styles import atom_radius, atom_color, get_style

from .annotations import (
    draw_distance,
    draw_angle,
    draw_dihedral,
)

from .styles import MODE_STYLE
from .geometry import project_geometry

# Conversion from graphical angstrom units to SVG user units.
SVG_SCALE = 100.0

def drawing_bounds(symbols, projected, style):
    """Calculate the graphical boundaries of the molecule."""
    if style.draw_atoms:
        radii = np.array([
            atom_radius(symbol) for symbol in symbols
        ])

        extents = np.column_stack((radii, radii))

    else:
        extents = np.array([
            label_extent(symbol, style)
            for symbol in symbols
        ])

    padding = style.margin + 0.5 * style.atom_outline_width

    xmin = np.min(projected[:, 0] - extents[:, 0]) - padding
    xmax = np.max(projected[:, 0] + extents[:, 0]) + padding
    ymin = np.min(projected[:, 1] - extents[:, 1]) - padding
    ymax = np.max(projected[:, 1] + extents[:, 1]) + padding

    return xmin, xmax, ymin, ymax


def svg_coordinates(projected, bounds):
    """Transform projected Cartesian coordinates into SVG coordinates."""
    xmin, xmax, ymin, ymax = bounds

    coordinates = np.empty_like(projected, dtype=float)

    coordinates[:, 0] = projected[:, 0] - xmin
    coordinates[:, 1] = ymax - projected[:, 1]

    return coordinates * SVG_SCALE

def draw_bond(drawing, symbols, coordinates, bond, style):
    """Draw a molecular connection."""
    i, j, order = bond

    start = coordinates[i]
    end = coordinates[j]

    bond_width = style.bond_width

    if "H" in (symbols[i], symbols[j]):
        bond_width = style.hydrogen_bond_width

    # Clip noncovalent connections at the atomic boundaries.
    if style.name == "ball-stick" and order in ("dashed", "dotted"):

        clipped = trim_bond(
            start,
            end,
            atom_radius(symbols[i]) * SVG_SCALE,
            atom_radius(symbols[j]) * SVG_SCALE,
            1.0,
        )

        if clipped is None:
            return

        start, end = clipped

    attributes = {
        "stroke": style.bond_color,
        "stroke_width": bond_width * SVG_SCALE,
        "stroke_linecap": "round",
    }

    pattern = dash_pattern(order, style)

    if pattern is not None:
        attributes["stroke_dasharray"] = pattern

    line = drawing.line(
        start=tuple(start),
        end=tuple(end),
        id=f"bond-{i + 1}-{j + 1}",
        **attributes,
    )

    drawing.add(line)

def draw_atom(
    drawing, symbol, position, index, style, indices=False
):
    """Draw an atom and its optional atomic label."""
    x, y = position

    group = drawing.g(
        id=f"atom-{symbol}{index + 1}"
    )

    if style.draw_atoms:

        outline_width = style.atom_outline_width

        if symbol == "H":
            outline_width = style.hydrogen_outline_width

        circle = drawing.circle(
            center=(x, y),
            r=atom_radius(symbol) * SVG_SCALE,
            fill=atom_color(symbol, style),
            stroke=style.atom_outline,
            stroke_width=outline_width * SVG_SCALE,
        )

        group.add(circle)

    # Atom indices are restricted to geometric representations.
    show_index = indices and style.draw_atoms

    if style.draw_labels or show_index:

        font_size = style.font_size

        if symbol == "H":
            font_size *= style.hydrogen_font_scale

        attributes = {
            "text_anchor": "middle",
            "dominant_baseline": "central",
            "font_family": style.font_family,
        }

        if show_index:
            text = str(index + 1)
            color = style.index_color

            # Reduce the font size for multi-digit indices.
            if len(text) > 1:
                font_size *= 2.0 / (len(text) + 1)

            if style.index_outline_width > 0.0:
                attributes["stroke"] = "#000000"
                attributes["stroke_width"] = (
                    style.index_outline_width * SVG_SCALE
                )
                attributes["stroke_linejoin"] = "round"

        else:
            text = symbol
            color = style.font_color

        label = drawing.text(
            text,
            insert=(x, y),
            font_size=font_size * SVG_SCALE,
            fill=color,
            **attributes,
        )

        group.add(label)

    drawing.add(group)

def render_svg(
    filename,
    symbols,
    projected,
    depth,
    bonds,
    style_name="flat",
    cartesian=None,
    indices=False,
    distances=(),
    angles=(),
    dihedrals=(),
):
    """Render a molecular geometry as an editable SVG."""
    style = get_style(style_name)

    natoms = len(symbols)

    projected = np.asarray(projected, dtype=float)
    depth = np.asarray(depth, dtype=float)

    if natoms == 0:
        raise ValueError("Cannot render an empty molecule.")

    if projected.shape != (natoms, 2):
        raise ValueError("Invalid projected coordinates.")

    if depth.shape != (natoms,):
        raise ValueError("Invalid atomic depths.")

    if not np.all(np.isfinite(projected)):
        raise ValueError("Non-finite projected coordinates.")

    if not np.all(np.isfinite(depth)):
        raise ValueError("Non-finite atomic depths.")

    # Validate the Cartesian geometry for annotations.
    has_annotations = bool(distances or angles or dihedrals)

    if has_annotations:

        if cartesian is None:
            raise ValueError(
                "Geometric annotations require Cartesian coordinates."
            )

        cartesian = np.asarray(cartesian, dtype=float)

        if cartesian.shape != (natoms, 3):
            raise ValueError("Invalid Cartesian coordinates.")

        if not np.all(np.isfinite(cartesian)):
            raise ValueError("Non-finite Cartesian coordinates.")

    # Calculate drawing dimensions.
    bounds = drawing_bounds(symbols, projected, style)

    xmin, xmax, ymin, ymax = bounds

    width = (xmax - xmin) * SVG_SCALE
    height = (ymax - ymin) * SVG_SCALE

    coordinates = svg_coordinates(projected, bounds)

    drawing = svgwrite.Drawing(
        filename=str(filename),
        size=(f"{width}px", f"{height}px"),
        profile="full",
    )

    drawing.viewbox(0, 0, width, height)

    if style_name == "ball-stick":

        draw_depth_sorted(
            drawing,
            symbols,
            coordinates,
            depth,
            bonds,
            style,
            indices=indices,
        )

    else:

        for bond in bonds:

            if style.multiple_bonds:
                draw_sketch_bond(
                    drawing, symbols, coordinates, bond, style
                )

            else:
                draw_bond(
                    drawing, symbols, coordinates, bond, style
                )

        for i in np.argsort(depth, kind="stable"):
            draw_atom(
                drawing,
                symbols[i],
                coordinates[i],
                i,
                style,
                indices=indices,
            )

    # Draw geometric annotations over the molecule.
    if has_annotations:

        draw_annotations(
            drawing,
            cartesian,
            coordinates,
            distances=distances,
            angles=angles,
            dihedrals=dihedrals,
        )

    drawing.save()

    return Path(filename)

def label_extent(symbol, style):
    """Estimate the half-width and half-height of an atomic label."""
    font_size = style.font_size

    if symbol == "H":
        font_size *= style.hydrogen_font_scale

    half_width = 0.35 * font_size * len(symbol)
    half_height = 0.50 * font_size

    return np.array([half_width, half_height])

def clip_bond(start, end, extent_start, extent_end):
    """Clip a bond against rectangular atomic label boundaries."""
    start = np.asarray(start, dtype=float)
    end = np.asarray(end, dtype=float)

    direction = end - start
    length = np.linalg.norm(direction)

    if length < 1e-12:
        return None

    direction /= length

    def boundary_distance(extent):
        distances = [
            extent[k] / abs(direction[k])
            for k in range(2)
            if abs(direction[k]) > 1e-12
        ]

        return min(distances)

    d1 = boundary_distance(extent_start)
    d2 = boundary_distance(extent_end)

    if d1 + d2 >= length:
        return None

    return (
        start + d1 * direction,
        end - d2 * direction,
    )

def bond_offsets(order, separation):
    """Return perpendicular offsets for multiple bonds."""
    if order == "2":
        return [-0.5 * separation, 0.5 * separation]

    if order == "3":
        return [-separation, 0.0, separation]

    if order == "aromatic":
        return [-0.5 * separation, 0.5 * separation]

    return [0.0]

def draw_sketch_bond(drawing, symbols, coordinates, bond, style):
    """Draw a chemical bond between atomic symbols."""
    i, j, order = bond

    start = coordinates[i]
    end = coordinates[j]

    direction = end - start
    length = np.linalg.norm(direction)

    if length < 1e-12:
        return

    direction /= length

    normal = np.array([
        -direction[1],
        direction[0],
    ])

    extent_start = label_extent(symbols[i], style)
    extent_end = label_extent(symbols[j], style)

    # Leave a small gap between bonds and atomic symbols.
    padding = 0.025

    extent_start = (extent_start + padding) * SVG_SCALE
    extent_end = (extent_end + padding) * SVG_SCALE

    offsets = bond_offsets(
        order,
        style.bond_separation * SVG_SCALE,
    )

    # Conservative clearance for parallel bond lines.
    clearance = max(abs(offset) for offset in offsets)

    clipped = clip_bond(
        start,
        end,
        extent_start + clearance,
        extent_end + clearance,
    )

    if clipped is None:
        return

    start, end = clipped

    group = drawing.g(
        id=f"bond-{i + 1}-{j + 1}"
    )

    for k, offset in enumerate(offsets):

        displacement = offset * normal

        attributes = {
            "stroke": style.bond_color,
            "stroke_width": style.bond_width * SVG_SCALE,
            "stroke_linecap": "round",
        }

        if order == "aromatic" and k == 1:
            pattern = dash_pattern("dashed", style)
        else:
            pattern = dash_pattern(order, style)

        if pattern is not None:
            attributes["stroke_dasharray"] = pattern

        line = drawing.line(
            start=tuple(start + displacement),
            end=tuple(end + displacement),
            **attributes,
        )

        group.add(line)

    drawing.add(group)

def dash_pattern(order, style):
    """Return the SVG dash pattern for a nonstandard bond."""
    if order == "dashed":
        length = style.dash_length
        gap = style.dash_gap

    elif order == "dotted":
        length = style.dot_length
        gap = style.dot_gap

    else:
        return None

    return f"{length * SVG_SCALE:g},{gap * SVG_SCALE:g}"

def draw_bond_segment(
    drawing, symbols, coordinates, bond, segment, style
):
    """Draw one half of a shortened molecular bond."""
    i, j, order = bond

    clipped = trim_bond(
        coordinates[i],
        coordinates[j],
        atom_radius(symbols[i]) * SVG_SCALE,
        atom_radius(symbols[j]) * SVG_SCALE,
        style.bond_trim,
    )

    if clipped is None:
        return

    start, end = clipped
    midpoint = 0.5 * (start + end)

    bond_width = style.bond_width

    if "H" in (symbols[i], symbols[j]):
        bond_width = style.hydrogen_bond_width

    if segment == 0:
        end = midpoint
    else:
        start = midpoint

    line = drawing.line(
        start=tuple(start),
        end=tuple(end),
        id=f"bond-{i + 1}-{j + 1}-{segment + 1}",
        stroke=style.bond_color,
        stroke_width=bond_width * SVG_SCALE,
        stroke_linecap="round",
    )

    drawing.add(line)


def draw_depth_sorted(
    drawing, symbols, coordinates, depth, bonds, style,
    indices=False,
):
    """Draw atoms and bond segments in depth order."""
    objects = []

    for i, z in enumerate(depth):
        objects.append((z, "atom", i, None))

    for bond in bonds:
        i, j, order = bond

        zi = depth[i]
        zj = depth[j]

        if order in ("dashed", "dotted"):
            z = 0.5 * (zi + zj)

            objects.append((z, "bond", bond, None))

        else:
            z1 = 0.25 * (3.0 * zi + zj)
            z2 = 0.25 * (zi + 3.0 * zj)

            objects.append((z1, "segment", bond, 0))
            objects.append((z2, "segment", bond, 1))

    objects.sort(
        key=lambda obj: (obj[0], obj[1] == "atom")
    )

    for z, kind, item, segment in objects:

        if kind == "atom":
            i = item

            draw_atom(
                drawing,
                symbols[i],
                coordinates[i],
                i,
                style,
                indices=indices,
            )

        elif kind == "bond":
            draw_bond(
                drawing,
                symbols,
                coordinates,
                item,
                style,
            )

        else:
            draw_bond_segment(
                drawing,
                symbols,
                coordinates,
                item,
                segment,
                style,
            )

def trim_bond(start, end, radius_start, radius_end, factor):
    """Shorten a projected bond at both atomic centers."""
    start = np.asarray(start, dtype=float)
    end = np.asarray(end, dtype=float)

    direction = end - start
    length = np.linalg.norm(direction)

    if length < 1e-12:
        return None

    direction /= length

    d1 = factor * radius_start
    d2 = factor * radius_end

    if d1 + d2 >= length:
        return None

    return (
        start + d1 * direction,
        end - d2 * direction,
    )

def draw_annotations(
    drawing, cartesian, projected,
    distances=(), angles=(), dihedrals=(),
):
    """Draw geometric annotations over the molecule."""
    annotation_types = [
        ("distance", distances, draw_distance),
        ("angle", angles, draw_angle),
        ("dihedral", dihedrals, draw_dihedral),
    ]

    for name, records, function in annotation_types:

        for n, indices in enumerate(records, start=1):

            # Create a temporary drawing for this annotation.
            temporary = svgwrite.Drawing(profile="full")

            function(
                temporary,
                cartesian,
                projected,
                indices,
                SVG_SCALE,
            )

            group = drawing.g(
                id=f"annotation-{name}-{n}"
            )

            for element in temporary.elements:

                if element.elementname == "defs":
                    continue

                if "id" in element.attribs:
                    identifier = element.attribs["id"]

                    element.attribs["id"] = (
                        f"{identifier}-{n}"
                    )

                group.add(element)

            drawing.add(group)

def overlay_bounds(symbols, geometries, style):
    """Calculate common drawing boundaries for mode geometries."""
    bounds = []

    for geometry in geometries:

        projected, _ = project_geometry(geometry)

        bounds.append(
            drawing_bounds(symbols, projected, style)
        )

    bounds = np.asarray(bounds)

    return (
        np.min(bounds[:, 0]),
        np.max(bounds[:, 1]),
        np.min(bounds[:, 2]),
        np.max(bounds[:, 3]),
    )

def draw_mode_geometry(
    drawing, symbols, geometry, bonds,
    bounds, identifier, opacity, indices=False,
):
    """Draw one molecular configuration as an SVG group."""
    style = get_style("ball-stick")

    projected, depth = project_geometry(geometry)

    coordinates = svg_coordinates(projected, bounds)

    group = drawing.g(
        id=identifier,
        opacity=opacity,
    )

    # Reuse the existing molecular renderer.
    temporary = svgwrite.Drawing(profile="full")

    draw_depth_sorted(
        temporary,
        symbols,
        coordinates,
        depth,
        bonds,
        style,
        indices=indices,
    )

    # Transfer graphical objects into the configuration group.
    for element in temporary.elements:

        if element.elementname == "defs":
            continue

        if "id" in element.attribs:
            element.attribs["id"] = (
                f"{identifier}-{element.attribs['id']}"
            )

        group.add(element)

    drawing.add(group)

def render_mode_overlay(
    filename, symbols, geometries, bonds, indices=False,
):
    """Render a normal mode as three superimposed geometries."""
    style = get_style("ball-stick")

    negative, equilibrium, positive = geometries

    natoms = len(symbols)

    for geometry in geometries:

        if geometry.shape != (natoms, 3):
            raise ValueError("Invalid mode geometry dimensions.")

        if not np.all(np.isfinite(geometry)):
            raise ValueError("Non-finite mode geometry.")

    bounds = overlay_bounds(
        symbols,
        geometries,
        style,
    )

    xmin, xmax, ymin, ymax = bounds

    width = (xmax - xmin) * SVG_SCALE
    height = (ymax - ymin) * SVG_SCALE

    drawing = svgwrite.Drawing(
        filename=str(filename),
        size=(f"{width}px", f"{height}px"),
        profile="full",
    )

    drawing.viewbox(0, 0, width, height)

    opacity = MODE_STYLE.displaced_opacity

    # Draw the displaced configurations first.
    draw_mode_geometry(
        drawing,
        symbols,
        negative,
        bonds,
        bounds,
        "mode-negative",
        opacity,
    )

    draw_mode_geometry(
        drawing,
        symbols,
        positive,
        bonds,
        bounds,
        "mode-positive",
        opacity,
    )

    # Draw the equilibrium configuration last.
    draw_mode_geometry(
        drawing,
        symbols,
        equilibrium,
        bonds,
        bounds,
        "mode-equilibrium",
        1.0,
        indices=indices,
    )

    drawing.save()

    return Path(filename)
