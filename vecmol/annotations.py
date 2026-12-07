"""Geometric annotations for molecular SVG illustrations."""

import numpy as np

from .geometry import bond_angle, dihedral_angle
from .styles import ANNOTATION_STYLE, atom_radius


def validate_indices(indices, natoms):
    """Convert one-based annotation indices to zero-based indices."""
    if any(i < 1 or i > natoms for i in indices):
        raise ValueError("Invalid annotation atom index.")

    if len(set(indices)) != len(indices):
        raise ValueError("Repeated atom indices in annotation.")

    return tuple(i - 1 for i in indices)


def draw_label(drawing, text, position, identifier, scale):
    """Draw an independently editable annotation label."""
    style = ANNOTATION_STYLE

    drawing.add(
        drawing.text(
            text,
            insert=tuple(position),
            id=identifier,
            text_anchor="middle",
            dominant_baseline="central",
            font_family=style.font_family,
            font_size=style.font_size * scale,
            fill=style.color,
        )
    )


def draw_distance(
    drawing, coordinates, projected, indices, scale
):
    """Draw the numerical value of an interatomic distance."""
    style = ANNOTATION_STYLE

    i, j = validate_indices(indices, len(coordinates))

    distance = np.linalg.norm(
        coordinates[j] - coordinates[i]
    )

    start = projected[i]
    end = projected[j]

    direction = end - start
    length = np.linalg.norm(direction)

    midpoint = 0.5 * (start + end)

    if length > 1e-12:
        direction /= length

        normal = np.array([
            -direction[1],
            direction[0],
        ])

    else:
        normal = np.array([0.0, -1.0])

    position = (
        midpoint
        + style.label_offset * scale * normal
    )

    text = f"{distance:.{style.distance_decimals}f} Å"

    draw_label(
        drawing,
        text,
        position,
        f"distance-label-{i + 1}-{j + 1}",
        scale,
    )

def draw_angle(
    drawing, coordinates, projected, indices, scale
):
    """Draw a bond angle and its projected angular arc."""
    style = ANNOTATION_STYLE

    i, j, k = validate_indices(indices, len(coordinates))

    angle = bond_angle(coordinates, i, j, k)

    center = projected[j]

    v1 = projected[i] - center
    v2 = projected[k] - center

    norm1 = np.linalg.norm(v1)
    norm2 = np.linalg.norm(v2)

    radius = style.arc_radius * scale

    if min(norm1, norm2) > 1e-12:

        theta1 = np.arctan2(v1[1], v1[0])
        theta2 = np.arctan2(v2[1], v2[0])

        delta = (
            (theta2 - theta1 + np.pi)
            % (2.0 * np.pi)
            - np.pi
        )

        radius = min(
            radius,
            0.7 * norm1,
            0.7 * norm2,
        )

        theta = np.linspace(
            theta1, theta1 + delta, 32
        )

        points = center + radius * np.column_stack([
            np.cos(theta),
            np.sin(theta),
        ])

        drawing.add(
            drawing.polyline(
                points=[tuple(p) for p in points],
                id=f"angle-arc-{i + 1}-{j + 1}-{k + 1}",
                fill="none",
                stroke=style.color,
                stroke_width=style.line_width * scale,
            )
        )

        middle = theta1 + 0.5 * delta

        direction = np.array([
            np.cos(middle),
            np.sin(middle),
        ])

    else:
        direction = np.array([0.0, -1.0])

    position = center + (
        radius + style.label_offset * scale
    ) * direction

    text = f"{angle:.{style.angle_decimals}f}°"

    draw_label(
        drawing,
        text,
        position,
        f"angle-label-{i + 1}-{j + 1}-{k + 1}",
        scale,
    )


def draw_dihedral(
    drawing, coordinates, projected, indices, scale
):
    """Draw a signed dihedral angle annotation."""
    style = ANNOTATION_STYLE

    i, j, k, l = validate_indices(
        indices, len(coordinates)
    )

    angle = dihedral_angle(
        coordinates, i, j, k, l
    )

    center = 0.5 * (
        projected[j] + projected[k]
    )

    direction = projected[k] - projected[j]
    length = np.linalg.norm(direction)

    if length > 1e-12:
        direction /= length

        normal = np.array([
            -direction[1],
            direction[0],
        ])

    else:
        normal = np.array([0.0, -1.0])

    position = center + (
        2.0 * style.label_offset * scale
    ) * normal

    text = f"{angle:.{style.angle_decimals}f}°"

    draw_label(
        drawing,
        text,
        position,
        f"dihedral-{i + 1}-{j + 1}-{k + 1}-{l + 1}",
        scale,
    )
