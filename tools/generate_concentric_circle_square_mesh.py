#!/usr/bin/env python3
"""Generate MFEM meshes for one or an array of concentric circle/square cells.

Each cell contains a circular region of ``diameter`` inside a square of
``side``.  The circle is represented by a polygon with ``circle_segments``
edges.  The square-minus-circle region is meshed by radial layers, so the
circle interface is conforming.

Element attributes:
  1: circle interiors
  2: square-minus-circle regions

For an array, cells are tiled with ``pitch`` equal to ``side``.  Internal cell
edges are ordinary interior edges; only the outside perimeter is written as a
mesh boundary.  This is appropriate when the 13 mm squares are a repeated
meshing/material pattern rather than disconnected domains.

Boundary attributes for the outside perimeter:
  1: bottom, 2: right, 3: top, 4: left
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path


def _outer_radius(theta: float, half_side: float) -> float:
    """Distance from the origin to the square boundary along ``theta``."""
    return half_side / max(abs(math.cos(theta)), abs(math.sin(theta)))


def _vertex_id(
    vertices: list[tuple[float, float]],
    vertex_map: dict[tuple[float, float], int],
    point: tuple[float, float],
) -> int:
    # The same local boundary point is reached from two adjacent cells. Round
    # only the dictionary key; retain the full-precision point in the mesh.
    key = (round(point[0], 12), round(point[1], 12))
    found = vertex_map.get(key)
    if found is not None:
        return found
    index = len(vertices)
    vertices.append(point)
    vertex_map[key] = index
    return index


def _add_cell(
    vertices: list[tuple[float, float]],
    vertex_map: dict[tuple[float, float], int],
    elements: list[tuple[int, int, int, int, int]],
    boundary_edges: list[tuple[int, int, int]],
    center: tuple[float, float],
    diameter: float,
    side: float,
    circle_segments: int,
    radial_layers: int,
    is_bottom: bool,
    is_right: bool,
    is_top: bool,
    is_left: bool,
    domain_min: tuple[float, float],
    domain_max: tuple[float, float],
) -> None:
    cx, cy = center
    radius = diameter / 2.0
    half_side = side / 2.0
    n = circle_segments

    rings: list[list[int]] = []
    for layer in range(radial_layers + 1):
        t = layer / radial_layers
        ring: list[int] = []
        for i in range(n):
            theta = 2.0 * math.pi * i / n
            r_outer = _outer_radius(theta, half_side)
            r = radius + t * (r_outer - radius)
            point = (cx + r * math.cos(theta), cy + r * math.sin(theta))
            ring.append(_vertex_id(vertices, vertex_map, point))
        rings.append(ring)

    inner = rings[0]
    center_id = _vertex_id(vertices, vertex_map, (cx, cy))
    for i in range(n):
        j = (i + 1) % n
        # The fan triangle is center -> inner[i] -> inner[j].
        elements.append((1, 2, center_id, inner[i], inner[j]))

    for layer in range(radial_layers):
        a = rings[layer]
        b = rings[layer + 1]
        for i in range(n):
            j = (i + 1) % n
            # Both triangles are counter-clockwise.
            elements.append((2, 2, a[i], b[i], b[j]))
            elements.append((2, 2, a[i], b[j], a[j]))

    outer = rings[-1]
    xmin, ymin = domain_min
    xmax, ymax = domain_max
    eps = 1.0e-10
    for i in range(n):
        j = (i + 1) % n
        x0, y0 = vertices[outer[i]]
        x1, y1 = vertices[outer[j]]
        attr = None
        if is_bottom and abs(y0 - ymin) < eps and abs(y1 - ymin) < eps:
            attr = 1
        elif is_right and abs(x0 - xmax) < eps and abs(x1 - xmax) < eps:
            attr = 2
        elif is_top and abs(y0 - ymax) < eps and abs(y1 - ymax) < eps:
            attr = 3
        elif is_left and abs(x0 - xmin) < eps and abs(x1 - xmin) < eps:
            attr = 4
        if attr is not None:
            boundary_edges.append((attr, outer[i], outer[j]))


def _write_mesh(
    output: Path,
    diameter: float,
    side: float,
    circle_segments: int,
    radial_layers: int,
    count_x: int,
    count_y: int,
    pitch: float,
) -> None:
    if diameter <= 0.0 or side <= 0.0:
        raise ValueError("diameter and side must be positive")
    if diameter >= side:
        raise ValueError("the circle diameter must be smaller than the square side")
    if circle_segments < 8 or circle_segments % 8:
        raise ValueError("circle_segments must be a multiple of 8 and at least 8")
    if radial_layers < 1:
        raise ValueError("radial_layers must be at least 1")
    if count_x < 1 or count_y < 1:
        raise ValueError("count_x and count_y must be at least 1")
    if not math.isclose(pitch, side, rel_tol=0.0, abs_tol=1.0e-12):
        raise ValueError("this tiled-cell generator currently requires pitch == side")

    half_extent_x = 0.5 * count_x * pitch
    half_extent_y = 0.5 * count_y * pitch
    domain_min = (-half_extent_x, -half_extent_y)
    domain_max = (half_extent_x, half_extent_y)
    vertices: list[tuple[float, float]] = []
    vertex_map: dict[tuple[float, float], int] = {}
    elements: list[tuple[int, int, int, int, int]] = []
    boundary_edges: list[tuple[int, int, int]] = []

    for iy in range(count_y):
        cy = domain_min[1] + (iy + 0.5) * pitch
        for ix in range(count_x):
            cx = domain_min[0] + (ix + 0.5) * pitch
            _add_cell(
                vertices,
                vertex_map,
                elements,
                boundary_edges,
                (cx, cy),
                diameter,
                side,
                circle_segments,
                radial_layers,
                iy == 0,
                ix == count_x - 1,
                iy == count_y - 1,
                ix == 0,
                domain_min,
                domain_max,
            )

    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", encoding="utf-8") as stream:
        stream.write("MFEM mesh v1.0\n\n")
        stream.write("dimension\n2\n\n")
        stream.write("elements\n")
        stream.write(f"{len(elements)}\n")
        for attribute, geometry, v0, v1, v2 in elements:
            stream.write(f"{attribute} {geometry} {v0} {v1} {v2}\n")
        stream.write("\nboundary\n")
        stream.write(f"{len(boundary_edges)}\n")
        for attribute, v0, v1 in boundary_edges:
            stream.write(f"{attribute} 1 {v0} {v1}\n")
        stream.write("\nvertices\n")
        stream.write(f"{len(vertices)}\n2\n")
        for x, y in vertices:
            stream.write(f"{x:.16g} {y:.16g}\n")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-o", "--output", type=Path, required=True)
    parser.add_argument("--diameter", type=float, default=10.0, help="circle diameter")
    parser.add_argument("--side", type=float, default=13.0, help="square side length")
    parser.add_argument("--circle-segments", type=int, default=64,
                        help="circle polygon edges; must be a multiple of 8")
    parser.add_argument("--radial-layers", type=int, default=2,
                        help="layers between circle and square boundary")
    parser.add_argument("--count-x", type=int, default=1, help="number of cells in x")
    parser.add_argument("--count-y", type=int, default=1, help="number of cells in y")
    parser.add_argument("--pitch", type=float, default=None,
                        help="cell pitch; currently must equal --side")
    args = parser.parse_args()
    pitch = args.side if args.pitch is None else args.pitch
    _write_mesh(
        args.output, args.diameter, args.side, args.circle_segments,
        args.radial_layers, args.count_x, args.count_y, pitch,
    )
    print(
        f"wrote {args.output}: cells={args.count_x}x{args.count_y}, "
        f"diameter={args.diameter:g}, side={args.side:g}, pitch={pitch:g}, "
        f"circle_segments={args.circle_segments}, radial_layers={args.radial_layers}"
    )


if __name__ == "__main__":
    main()
