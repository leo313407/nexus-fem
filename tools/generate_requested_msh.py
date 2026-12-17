#!/usr/bin/env python3
"""Generate three conforming 2-D Gmsh v2.2 meshes for NEXUS heat transfer.

The meshes use straight-sided triangles and polygonal approximations of circles.
The circle interfaces are conforming, and each material region has a distinct
Gmsh physical/element attribute.  The output is intentionally Gmsh ``.msh``
(v2.2 ASCII), which MFEM/NEXUS can read directly.  Geometry is constructed in
millimetres for convenient specification, then written in metres because NEXUS
case quantities use SI units.
"""

from __future__ import annotations

import argparse
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

Point = tuple[float, float]
Triangle = tuple[int, int, int, int]  # attribute, node ids (0-based)
Line = tuple[int, int, int]           # attribute, node ids (0-based)
MM_TO_M = 1.0e-3


class MeshBuilder:
    def __init__(self) -> None:
        self.nodes: list[Point] = []
        self.node_map: dict[tuple[float, float], int] = {}
        self.triangles: list[Triangle] = []
        self.lines: list[Line] = []
        self.line_keys: set[tuple[int, int, int]] = set()

    def node(self, p: Point) -> int:
        # 11 decimal places is enough to merge independently calculated shared
        # Voronoi/outer-boundary points without changing the physical geometry.
        key = (round(p[0], 11), round(p[1], 11))
        if key not in self.node_map:
            self.node_map[key] = len(self.nodes)
            self.nodes.append(p)
        return self.node_map[key]

    def triangle(self, attribute: int, a: int, b: int, c: int) -> None:
        pa, pb, pc = self.nodes[a], self.nodes[b], self.nodes[c]
        area2 = (pb[0] - pa[0]) * (pc[1] - pa[1]) - (pb[1] - pa[1]) * (pc[0] - pa[0])
        if area2 < 0.0:
            b, c = c, b
            area2 = -area2
        if area2 < 1.0e-12:
            raise ValueError(f"degenerate triangle: {a}, {b}, {c}")
        self.triangles.append((attribute, a, b, c))

    def line(self, attribute: int, a: int, b: int) -> None:
        key = (attribute, min(a, b), max(a, b))
        if key not in self.line_keys:
            self.line_keys.add(key)
            self.lines.append((attribute, a, b))


def regular_polygon(center: Point, radius: float, n: int, phase: float = 0.0) -> list[Point]:
    cx, cy = center
    return [(cx + radius * math.cos(phase + 2.0 * math.pi * i / n),
             cy + radius * math.sin(phase + 2.0 * math.pi * i / n)) for i in range(n)]


def add_radial_disk(builder: MeshBuilder, center: Point, radius: float,
                    attribute: int, boundary: list[int] | None = None,
                    radial_radii: tuple[float, ...] = (1.0, 2.0, 3.0, 4.0),
                    angular_counts: tuple[int, ...] = (16, 24, 32, 48)) -> list[int]:
    """Add a disk with graded radial and angular resolution.

    The center-to-first-ring fan plus the ring-to-ring bands gives five radial
    bands for the default radii.  Inner rings deliberately use fewer points
    around the circumference than the 64-point interface, so element edge
    lengths remain reasonably uniform instead of creating many tiny inner
    elements.
    """
    if len(radial_radii) != len(angular_counts):
        raise ValueError("radial_radii and angular_counts must have equal length")
    if not radial_radii or radial_radii[-1] >= radius:
        raise ValueError("interior radial rings must lie strictly inside the disk")
    if any(r0 >= r1 for r0, r1 in zip(radial_radii, radial_radii[1:])):
        raise ValueError("radial_radii must be strictly increasing")
    if any(n < 3 for n in angular_counts):
        raise ValueError("each angular ring must have at least 3 points")

    rings: list[list[int]] = []
    for r, n in zip(radial_radii, angular_counts):
        rings.append([builder.node(p) for p in regular_polygon(center, r, n)])

    if boundary is None:
        boundary = [builder.node(p) for p in regular_polygon(center, radius, 64)]
    rings.append(boundary)

    center_id = builder.node(center)
    first = rings[0]
    for i, a in enumerate(first):
        builder.triangle(attribute, center_id, a, first[(i + 1) % len(first)])
    for inner, outer in zip(rings, rings[1:]):
        bridge_loops(builder, inner, outer, attribute)
    return boundary


def add_square_annulus(builder: MeshBuilder, center: Point, radius: float, side: float,
                        circle_attribute: int, matrix_attribute: int,
                        circle_n: int = 64, radial_layers: int = 4,
                        outer_bounds: tuple[float, float, float, float] | None = None) -> None:
    """Add a circle plus a square cell annulus with shared cell-edge nodes."""
    cx, cy = center
    half = side / 2.0
    if radial_layers < 1:
        raise ValueError("radial_layers must be at least 1")

    # Circle interior: five radial bands, with fewer angular points on inner
    # rings and 64 points on the material interface.
    circle_boundary = [builder.node(p) for p in regular_polygon(center, radius, circle_n)]
    add_radial_disk(
        builder, center, radius, circle_attribute, boundary=circle_boundary,
        radial_radii=(1.0, 2.0, 3.0, 4.0),
        angular_counts=(16, 24, 32, 48),
    )

    # Matrix rings: the first ring is the circle interface and the final ring
    # is exactly the square boundary.  All cells therefore share edge nodes.
    rings: list[list[int]] = [circle_boundary]
    for layer in range(radial_layers + 1):
        ring: list[int] = []
        for i in range(circle_n):
            theta = 2.0 * math.pi * i / circle_n
            c = max(abs(math.cos(theta)), abs(math.sin(theta)))
            r_outer = half / c
            s = layer / radial_layers
            r = radius + s * (r_outer - radius)
            ring.append(builder.node((cx + r * math.cos(theta), cy + r * math.sin(theta))))
        rings.append(ring)

    # Matrix annulus.  The first ring is the circle boundary and the final ring
    # is exactly the cell boundary.  All cells therefore share edge nodes.
    for layer in range(1, len(rings) - 1):
        a, b = rings[layer], rings[layer + 1]
        for i in range(circle_n):
            j = (i + 1) % circle_n
            builder.triangle(matrix_attribute, a[i], b[i], b[j])
            builder.triangle(matrix_attribute, a[i], b[j], a[j])

    if outer_bounds is not None:
        xmin, ymin, xmax, ymax = outer_bounds
        outer = rings[-1]
        eps = 1.0e-9
        for i in range(circle_n):
            j = (i + 1) % circle_n
            x0, y0 = builder.nodes[outer[i]]
            x1, y1 = builder.nodes[outer[j]]
            attr = None
            if abs(y0 - ymin) < eps and abs(y1 - ymin) < eps:
                attr = 1
            elif abs(x0 - xmax) < eps and abs(x1 - xmax) < eps:
                attr = 2
            elif abs(y0 - ymax) < eps and abs(y1 - ymax) < eps:
                attr = 3
            elif abs(x0 - xmin) < eps and abs(x1 - xmin) < eps:
                attr = 4
            if attr is not None:
                builder.line(attr, outer[i], outer[j])


def write_gmsh(path: Path, builder: MeshBuilder) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as f:
        f.write("$MeshFormat\n2.2 0 8\n$EndMeshFormat\n")
        f.write("$Nodes\n%d\n" % len(builder.nodes))
        # The generator dimensions are specified in mm; NEXUS consumes SI
        # coordinates, so store the final Gmsh node coordinates in metres.
        for i, (x, y) in enumerate(builder.nodes, start=1):
            f.write(f"{i} {x * MM_TO_M:.16g} {y * MM_TO_M:.16g} 0\n")
        f.write("$EndNodes\n")
        # Lines first, followed by triangles.  Two tags are physical and
        # geometrical entity/attribute; MFEM uses the first one as attribute.
        ne = len(builder.lines) + len(builder.triangles)
        f.write("$Elements\n%d\n" % ne)
        eid = 1
        for attr, a, b in builder.lines:
            f.write(f"{eid} 1 2 {attr} {attr} {a + 1} {b + 1}\n")
            eid += 1
        for attr, a, b, c in builder.triangles:
            f.write(f"{eid} 2 2 {attr} {attr} {a + 1} {b + 1} {c + 1}\n")
            eid += 1
        f.write("$EndElements\n")


def generate_single(path: Path) -> None:
    b = MeshBuilder()
    side = pitch = 15.0
    bounds = (-side / 2.0, -side / 2.0, side / 2.0, side / 2.0)
    add_square_annulus(b, (0.0, 0.0), 5.0, side, 1, 2, outer_bounds=bounds)
    write_gmsh(path, b)


def generate_array(path: Path, nx: int = 17, ny: int = 17) -> None:
    b = MeshBuilder()
    pitch = side = 15.0
    xmin, ymin = -0.5 * nx * pitch, -0.5 * ny * pitch
    xmax, ymax = -xmin, -ymin
    for iy in range(ny):
        for ix in range(nx):
            cx = xmin + (ix + 0.5) * pitch
            cy = ymin + (iy + 0.5) * pitch
            attr = 1 + iy * nx + ix
            add_square_annulus(
                b, (cx, cy), 5.0, side, attr, nx * ny + 1,
                outer_bounds=(xmin, ymin, xmax, ymax),
            )
    write_gmsh(path, b)


def polygon_area(poly: list[Point]) -> float:
    return 0.5 * sum(poly[i][0] * poly[(i + 1) % len(poly)][1] -
                     poly[(i + 1) % len(poly)][0] * poly[i][1]
                     for i in range(len(poly)))


def clip_halfplane(poly: list[Point], normal: Point, rhs: float) -> list[Point]:
    """Keep points x with dot(normal,x) <= rhs."""
    if not poly:
        return []
    out: list[Point] = []
    eps = 1.0e-11
    for a, b in zip(poly, poly[1:] + poly[:1]):
        fa = normal[0] * a[0] + normal[1] * a[1] - rhs
        fb = normal[0] * b[0] + normal[1] * b[1] - rhs
        ina, inb = fa <= eps, fb <= eps
        if ina:
            out.append(a)
        if ina != inb:
            t = fa / (fa - fb)
            out.append((a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])))
    # Remove consecutive duplicates caused by clipping at a vertex.
    cleaned: list[Point] = []
    for p in out:
        if not cleaned or math.hypot(p[0] - cleaned[-1][0], p[1] - cleaned[-1][1]) > 1.0e-9:
            cleaned.append(p)
    if len(cleaned) > 1 and math.hypot(cleaned[0][0] - cleaned[-1][0], cleaned[0][1] - cleaned[-1][1]) < 1.0e-9:
        cleaned.pop()
    return cleaned


def voronoi_cell(center: Point, centers: list[Point], outer: list[Point]) -> list[Point]:
    poly = outer[:]
    for other in centers:
        if other == center:
            continue
        normal = (other[0] - center[0], other[1] - center[1])
        rhs = 0.5 * (other[0] * other[0] + other[1] * other[1] -
                     center[0] * center[0] - center[1] * center[1])
        poly = clip_halfplane(poly, normal, rhs)
    if polygon_area(poly) < 0.0:
        poly.reverse()
    return poly


def subdivided_loop(builder: MeshBuilder, poly: list[Point], subdivisions: int) -> list[int]:
    ids: list[int] = []
    for a, b in zip(poly, poly[1:] + poly[:1]):
        for k in range(subdivisions):
            t = k / subdivisions
            ids.append(builder.node((a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1]))))
    return ids


def loop_lengths(builder: MeshBuilder, loop: list[int]) -> list[float]:
    lengths = []
    total = 0.0
    for i, a in enumerate(loop):
        b = loop[(i + 1) % len(loop)]
        pa, pb = builder.nodes[a], builder.nodes[b]
        total += math.hypot(pb[0] - pa[0], pb[1] - pa[1])
        lengths.append(total)
    return [x / total for x in lengths]


def bridge_loops(builder: MeshBuilder, inner: list[int], outer: list[int], attribute: int) -> None:
    """Triangulate a convex annulus by a perimeter-length zipper."""
    if polygon_area([builder.nodes[i] for i in inner]) < 0:
        inner = list(reversed(inner))
    if polygon_area([builder.nodes[i] for i in outer]) < 0:
        outer = list(reversed(outer))
    ni, no = len(inner), len(outer)
    fi = loop_lengths(builder, inner)
    fo = loop_lengths(builder, outer)
    i = j = 0
    prev_i = 0.0
    prev_o = 0.0
    while i < ni or j < no:
        next_i = fi[i] if i < ni else 1.0
        next_o = fo[j] if j < no else 1.0
        if abs(next_i - next_o) < 1.0e-10:
            if i < ni and j < no:
                builder.triangle(attribute, inner[i], outer[j], inner[(i + 1) % ni])
                builder.triangle(attribute, inner[(i + 1) % ni], outer[j], outer[(j + 1) % no])
            i += 1
            j += 1
            prev_i, prev_o = next_i, next_o
        elif next_i < next_o:
            if i < ni:
                builder.triangle(attribute, inner[i], outer[j % no], inner[(i + 1) % ni])
            i += 1
            prev_i = next_i
        else:
            if j < no:
                builder.triangle(attribute, inner[i % ni], outer[j], outer[(j + 1) % no])
            j += 1
            prev_o = next_o
    # The zipper above uses closed loops and should close at the seam.  A
    # small count mismatch is expected; no extra triangles are needed.


def classify_hex_edge(p: Point, q: Point, hex_vertices: list[Point]) -> int | None:
    """Return 1..6 for an outer hex edge, else None."""
    mx, my = 0.5 * (p[0] + q[0]), 0.5 * (p[1] + q[1])
    for k, (a, b) in enumerate(zip(hex_vertices, hex_vertices[1:] + hex_vertices[:1]), start=1):
        cross = (b[0] - a[0]) * (my - a[1]) - (b[1] - a[1]) * (mx - a[0])
        dot = (mx - a[0]) * (mx - b[0]) + (my - a[1]) * (my - b[1])
        if abs(cross) < 1.0e-8 and dot <= 1.0e-8:
            return k
    return None


def _orient(a: Point, b: Point, c: Point) -> float:
    return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])


def _proper_segments_intersect(a: Point, b: Point, c: Point, d: Point) -> bool:
    """Whether two open line segments cross (shared endpoints are excluded)."""
    eps = 1.0e-10
    ac = _orient(a, b, c)
    ad = _orient(a, b, d)
    ca = _orient(c, d, a)
    cb = _orient(c, d, b)
    return ((ac > eps and ad < -eps) or (ac < -eps and ad > eps)) and \
           ((ca > eps and cb < -eps) or (ca < -eps and cb > eps))


def _edge_adjacency(triangles: list[list[int]]) -> dict[tuple[int, int], list[int]]:
    adjacency: dict[tuple[int, int], list[int]] = {}
    for ti, tri in enumerate(triangles):
        for k in range(3):
            edge = tuple(sorted((tri[k], tri[(k + 1) % 3])))
            adjacency.setdefault(edge, []).append(ti)
    return adjacency


def _recover_constraints(points: list[Point], triangles: list[list[int]],
                         constraints: set[tuple[int, int]]) -> None:
    """Recover non-intersecting polygon edges by local Delaunay edge flips."""
    for wanted in constraints:
        if wanted[0] == wanted[1]:
            continue
        for _ in range(10000):
            adjacency = _edge_adjacency(triangles)
            if wanted in adjacency:
                break
            a, b = wanted
            pa, pb = points[a], points[b]
            candidates: list[tuple[float, tuple[int, int], list[int]]] = []
            den = (pb[0] - pa[0]) ** 2 + (pb[1] - pa[1]) ** 2
            for edge, adjacent in adjacency.items():
                if edge in constraints or len(adjacent) != 2:
                    continue
                u, v = edge
                if u in wanted or v in wanted:
                    continue
                if not _proper_segments_intersect(pa, pb, points[u], points[v]):
                    continue
                t = ((points[u][0] - pa[0]) * (pb[0] - pa[0]) +
                     (points[u][1] - pa[1]) * (pb[1] - pa[1])) / den
                candidates.append((t, edge, adjacent))
            candidates.sort(key=lambda item: item[0])
            flipped = False
            for _, (u, v), (t0, t1) in candidates:
                tri0, tri1 = triangles[t0], triangles[t1]
                c = next(x for x in tri0 if x not in (u, v))
                d = next(x for x in tri1 if x not in (u, v))
                new_edge = tuple(sorted((c, d)))
                if new_edge in adjacency or new_edge in constraints:
                    continue
                if _orient(points[u], points[v], points[c]) * _orient(points[u], points[v], points[d]) >= -1.0e-12:
                    continue
                if _orient(points[c], points[d], points[u]) * _orient(points[c], points[d], points[v]) >= -1.0e-12:
                    continue
                triangles[t0] = [c, d, u]
                triangles[t1] = [d, c, v]
                flipped = True
                break
            if not flipped:
                raise RuntimeError(f"unable to recover constrained edge {wanted}")
        else:
            raise RuntimeError(f"too many edge flips while recovering {wanted}")


def generate_hex7(path: Path) -> None:
    # A constrained Delaunay triangulation is used here instead of connecting
    # every circle to a Voronoi-cell vertex.  The latter is topologically valid
    # but produces very long, poorly conditioned triangles in the matrix.
    try:
        import numpy as np
        from scipy.spatial import Delaunay
    except ImportError as exc:  # pragma: no cover - dependency is available in NEXUS env
        raise RuntimeError("the hexagonal mesh requires numpy and scipy") from exc

    b = MeshBuilder()
    radius = 5.0
    pitch = 15.0
    outer_side = 30.0
    centers = [(0.0, 0.0)] + [
        (pitch * math.cos(math.pi * k / 3.0), pitch * math.sin(math.pi * k / 3.0))
        for k in range(6)
    ]
    # A regular hexagon of side length 30; vertices are CCW and edge attributes
    # 1..6 follow this order.
    outer = regular_polygon((0.0, 0.0), outer_side, 6, phase=0.0)
    constraints: set[tuple[int, int]] = set()
    boundary_attributes: dict[tuple[int, int], int] = {}

    # The outer hexagon has 12 subdivisions per side, giving boundary edges of
    # approximately 2.5 mm.  The six boundary attributes follow the CCW edge
    # order of ``outer``.
    outer_loops: list[list[int]] = []
    for edge_attr, (p0, p1) in enumerate(zip(outer, outer[1:] + outer[:1]), start=1):
        loop = []
        for k in range(12):
            t = k / 12.0
            loop.append(b.node((p0[0] + t * (p1[0] - p0[0]),
                                p0[1] + t * (p1[1] - p0[1]))))
        outer_loops.append(loop)
        for k, a in enumerate(loop):
            z = loop[(k + 1) % len(loop)] if k + 1 < len(loop) else b.node(p1)
            constraints.add(tuple(sorted((a, z))))
            boundary_attributes[tuple(sorted((a, z)))] = edge_attr

    # Add only the 64-point interfaces before the matrix triangulation.  The
    # interior rings are inserted explicitly after the matrix is triangulated,
    # otherwise scipy's unconstrained Delaunay mesh could destroy their radial
    # structure.
    circle_boundaries: list[list[int]] = []
    for center in centers:
        boundary = [b.node(p) for p in regular_polygon(center, radius, 64)]
        circle_boundaries.append(boundary)
        for a, z in zip(boundary, boundary[1:] + boundary[:1]):
            constraints.add(tuple(sorted((a, z))))

    # A 2.5 mm background lattice keeps the matrix elements compact.  Points
    # outside the hexagon are harmless to scipy's triangulation but are not
    # retained as finite elements below.
    for ix in range(-12, 13):
        for iy in range(-11, 12):
            p = (2.5 * ix, 2.5 * iy)
            if all(_orient(outer[k], outer[(k + 1) % 6], p) >= -1.0e-9 for k in range(6)):
                b.node(p)

    scipy_points = np.asarray(b.nodes, dtype=float)
    scipy_triangles = [list(map(int, tri)) for tri in Delaunay(scipy_points).simplices]
    _recover_constraints(b.nodes, scipy_triangles, constraints)

    # Keep the triangles inside the outer hexagon and assign circle/material
    # attributes using their centroids.  Constraint recovery guarantees that a
    # retained triangle cannot cross a circle interface.
    for tri in scipy_triangles:
        centroid = tuple(sum(b.nodes[i][j] for i in tri) / 3.0 for j in (0, 1))
        if not all(_orient(outer[k], outer[(k + 1) % 6], centroid) >= -1.0e-8 for k in range(6)):
            continue
        inside_circle = False
        for region, center in enumerate(centers, start=1):
            if (centroid[0] - center[0]) ** 2 + (centroid[1] - center[1]) ** 2 < radius ** 2:
                inside_circle = True
                break
        # The circle interiors are meshed explicitly below with radial bands.
        # Constraint recovery guarantees that no retained matrix triangle can
        # cross an interface edge.
        if inside_circle:
            continue
        b.triangle(8, tri[0], tri[1], tri[2])

    # Build each circular material region explicitly with five radial bands.
    # The inner rings have 16/24/32/48 points and the interface has 64 points.
    for region, (center, boundary) in enumerate(zip(centers, circle_boundaries), start=1):
        add_radial_disk(
            b, center, radius, region, boundary=boundary,
            radial_radii=(1.0, 2.0, 3.0, 4.0),
            angular_counts=(16, 24, 32, 48),
        )

    # Only the six physical outer boundary edges are exported.  Circle
    # interfaces are internal edges and need no boundary attribute.
    adjacency = _edge_adjacency([list(t[1:]) for t in b.triangles])
    for edge, attribute in boundary_attributes.items():
        if edge in adjacency:
            b.line(attribute, edge[0], edge[1])
    write_gmsh(path, b)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", type=Path, default=Path("examples/geometry"))
    args = parser.parse_args()
    generate_single(args.outdir / "single_cell_d10_pitch15.msh")
    generate_hex7(args.outdir / "hex7_d10_pitch15_side30.msh")
    generate_array(args.outdir / "square17x17_d10_pitch15.msh")
    print(f"wrote meshes to {args.outdir}")


if __name__ == "__main__":
    main()
