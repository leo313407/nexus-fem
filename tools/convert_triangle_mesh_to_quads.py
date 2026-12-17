#!/usr/bin/env python3
"""Convert conforming triangular Gmsh v2.2 meshes to conforming all-quadrilateral meshes.

Each input triangle is split into three quadrilaterals by inserting its edge
midpoints and centroid.  This is a topologically conforming subdivision: the
same edge midpoint is shared by the two triangles on either side of an edge,
so no hanging nodes are introduced.  Material and boundary attributes are
preserved.
"""
from __future__ import annotations

import argparse
import math
from collections import Counter
from pathlib import Path
from typing import Iterable

Point = tuple[float, float, float]
Tri = tuple[int, int, int, int]  # attribute, node ids (0-based)
Line = tuple[int, int, int]      # attribute, node ids (0-based)
Quad = tuple[int, int, int, int, int]  # attribute, node ids (0-based)


def read_gmsh(path: Path) -> tuple[list[Point], list[Line], list[Tri]]:
    lines = path.read_text(encoding="utf-8").splitlines()
    def block(name: str, end: str) -> list[str]:
        try:
            i = lines.index(name)
            j = lines.index(end, i + 1)
        except ValueError as exc:
            raise ValueError(f"{path}: missing {name}/{end} block") from exc
        return lines[i + 1:j]

    nb = block("$Nodes", "$EndNodes")
    n = int(nb[0])
    nodes: list[Point] = []
    by_id: dict[int, int] = {}
    for row in nb[1:1 + n]:
        a = row.split()
        if len(a) < 4:
            raise ValueError(f"{path}: malformed node row: {row}")
        by_id[int(a[0])] = len(nodes)
        nodes.append((float(a[1]), float(a[2]), float(a[3])))

    eb = block("$Elements", "$EndElements")
    ne = int(eb[0])
    boundary: list[Line] = []
    triangles: list[Tri] = []
    for row in eb[1:1 + ne]:
        a = row.split()
        if len(a) < 3:
            raise ValueError(f"{path}: malformed element row: {row}")
        typ, nt = int(a[1]), int(a[2])
        tags = [int(x) for x in a[3:3 + nt]]
        attr = tags[0] if tags else 1
        ids = [by_id[int(x)] for x in a[3 + nt:]]
        if typ == 1 and len(ids) == 2:
            boundary.append((attr, ids[0], ids[1]))
        elif typ == 2 and len(ids) == 3:
            triangles.append((attr, ids[0], ids[1], ids[2]))
        elif typ in (15, 8, 3, 9, 16, 10, 36):
            # Point, higher-order line, quad and other unsupported 2-D types
            # are intentionally rejected below rather than silently changing
            # the mesh.
            raise ValueError(f"{path}: expected linear triangles/lines only, found element type {typ}")
        else:
            raise ValueError(f"{path}: unsupported element type {typ}")
    if not triangles:
        raise ValueError(f"{path}: no triangular volume elements found")
    return nodes, boundary, triangles


def cross2(a: Point, b: Point, c: Point) -> float:
    return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])


def convert(nodes: list[Point], boundary: list[Line], triangles: list[Tri]) -> tuple[list[Point], list[Line], list[Quad]]:
    out_nodes = list(nodes)
    edge_mid: dict[tuple[int, int], int] = {}

    def midpoint(a: int, b: int) -> int:
        key = (a, b) if a < b else (b, a)
        found = edge_mid.get(key)
        if found is not None:
            return found
        pa, pb = out_nodes[a], out_nodes[b]
        idx = len(out_nodes)
        out_nodes.append(((pa[0] + pb[0]) * 0.5,
                          (pa[1] + pb[1]) * 0.5,
                          (pa[2] + pb[2]) * 0.5))
        edge_mid[key] = idx
        return idx

    quads: list[Quad] = []
    for attr, a0, b0, c0 in triangles:
        a, b, c = a0, b0, c0
        if cross2(out_nodes[a], out_nodes[b], out_nodes[c]) < 0.0:
            b, c = c, b
        area2 = cross2(out_nodes[a], out_nodes[b], out_nodes[c])
        if area2 <= 1.0e-18:
            raise ValueError(f"degenerate input triangle ({a0}, {b0}, {c0})")
        mab = midpoint(a, b)
        mbc = midpoint(b, c)
        mca = midpoint(c, a)
        pa, pb, pc = out_nodes[a], out_nodes[b], out_nodes[c]
        g = len(out_nodes)
        out_nodes.append(((pa[0] + pb[0] + pc[0]) / 3.0,
                          (pa[1] + pb[1] + pc[1]) / 3.0,
                          (pa[2] + pb[2] + pc[2]) / 3.0))
        quads.extend([
            (attr, a, mab, g, mca),
            (attr, b, mbc, g, mab),
            (attr, c, mca, g, mbc),
        ])

    # Split each original boundary edge at the same midpoint used by the
    # volume subdivision.  Avoid duplicate line elements if the source file
    # contains repeated boundary records.
    out_lines: list[Line] = []
    seen: set[tuple[int, int, int]] = set()
    for attr, a, b in boundary:
        m = midpoint(a, b)
        for u, v in ((a, m), (m, b)):
            key = (attr, min(u, v), max(u, v))
            if key not in seen:
                seen.add(key)
                out_lines.append((attr, u, v))
    # Some constrained triangulators retain background points that are inside
    # excluded regions but are not referenced by any retained triangle.  Do
    # not carry such orphan vertices into the final MFEM mesh: they are not
    # geometric degrees of freedom and make mesh/node counts misleading.
    used: set[int] = set()
    for _, a, b in out_lines:
        used.update((a, b))
    for _, a, b, c, d in quads:
        used.update((a, b, c, d))
    remap: dict[int, int] = {}
    compact_nodes: list[Point] = []
    for old, point in enumerate(out_nodes):
        if old in used:
            remap[old] = len(compact_nodes)
            compact_nodes.append(point)
    compact_lines = [(attr, remap[a], remap[b]) for attr, a, b in out_lines]
    compact_quads = [(attr, remap[a], remap[b], remap[c], remap[d])
                     for attr, a, b, c, d in quads]
    return compact_nodes, compact_lines, compact_quads


def write_gmsh(path: Path, nodes: list[Point], boundary: list[Line], quads: list[Quad]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as f:
        f.write("$MeshFormat\n2.2 0 8\n$EndMeshFormat\n")
        f.write(f"$Nodes\n{len(nodes)}\n")
        for i, (x, y, z) in enumerate(nodes, start=1):
            f.write(f"{i} {x:.16g} {y:.16g} {z:.16g}\n")
        f.write("$EndNodes\n")
        f.write(f"$Elements\n{len(boundary) + len(quads)}\n")
        eid = 1
        for attr, a, b in boundary:
            f.write(f"{eid} 1 2 {attr} {attr} {a + 1} {b + 1}\n")
            eid += 1
        for attr, a, b, c, d in quads:
            f.write(f"{eid} 3 2 {attr} {attr} {a + 1} {b + 1} {c + 1} {d + 1}\n")
            eid += 1
        f.write("$EndElements\n")


def verify(nodes: list[Point], boundary: list[Line], quads: list[Quad], source_tris: int) -> dict[str, object]:
    areas: list[float] = []
    edges: Counter[tuple[int, int]] = Counter()
    for attr, a, b, c, d in quads:
        poly = [nodes[i] for i in (a, b, c, d)]
        area2 = sum(poly[i][0] * poly[(i + 1) % 4][1] - poly[(i + 1) % 4][0] * poly[i][1] for i in range(4))
        if area2 <= 0.0:
            raise ValueError(f"non-positive quad {a,b,c,d}, signed area={area2/2:g}")
        # Check no repeated vertex in a quad and no self-intersecting bow tie.
        if len({a, b, c, d}) != 4:
            raise ValueError(f"repeated vertex in quad {a,b,c,d}")
        areas.append(area2 / 2.0)
        for u, v in ((a, b), (b, c), (c, d), (d, a)):
            edges[(min(u, v), max(u, v))] += 1
    if len(quads) != 3 * source_tris:
        raise ValueError("quad count is not three per source triangle")
    # Every edge in a pure 2-D conforming mesh occurs once (boundary) or twice.
    boundary_keys = {(min(a, b), max(a, b)) for _, a, b in boundary}
    bad = [e for e, n in edges.items() if n not in (1, 2)]
    if bad:
        raise ValueError(f"invalid edge incidence for {len(bad)} edges")
    dangling = [e for e, n in edges.items() if n == 1 and e not in boundary_keys]
    if dangling:
        raise ValueError(f"{len(dangling)} mesh boundary edges have no boundary attribute")
    return {
        "nodes": len(nodes), "boundary": len(boundary), "quads": len(quads),
        "source_triangles": source_tris, "min_area": min(areas), "max_area": max(areas),
        "attributes": sorted({a for a, *_ in quads}),
        "boundary_attributes": sorted({a for a, *_ in boundary}),
    }


def render_preview(path: Path, nodes: list[Point], boundary: list[Line], quads: list[Quad], title: str, max_polys: int = 250000) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection, LineCollection
    import numpy as np

    # For the 17x17 case a full mesh-line rendering is unnecessarily dense.
    # Keep all polygons for the colour field but draw a deterministic subset of
    # edges so the preview remains readable and fast.
    polys = [[(nodes[i][0], nodes[i][1]) for i in q[1:]] for q in quads]
    attrs = np.asarray([q[0] for q in quads], dtype=float)
    fig, ax = plt.subplots(figsize=(9, 9), dpi=180)
    cmap = plt.get_cmap("turbo")
    unique = sorted(set(int(x) for x in attrs))
    if len(unique) <= 20:
        colors = [cmap((int(a) - min(unique)) / max(1, max(unique) - min(unique))) for a in attrs]
    else:
        # Categorical but smoothly varying palette for 289 regions.
        colors = [cmap((int(a) - 1) / max(1, max(unique) - 1)) if int(a) < max(unique) else (0.75, 0.75, 0.75, 1.0) for a in attrs]
    pc = PolyCollection(polys, facecolors=colors, edgecolors="none", linewidths=0)
    ax.add_collection(pc)

    # Draw all boundary edges, and a bounded number of volume edges.
    edge_set: set[tuple[int, int]] = set()
    for _, a, b in boundary:
        edge_set.add((min(a, b), max(a, b)))
    if len(quads) <= max_polys:
        for _, a, b, c, d in quads:
            for u, v in ((a, b), (b, c), (c, d), (d, a)):
                edge_set.add((min(u, v), max(u, v)))
    else:
        stride = max(1, len(quads) // max_polys)
        for qi in range(0, len(quads), stride):
            _, a, b, c, d = quads[qi]
            for u, v in ((a, b), (b, c), (c, d), (d, a)):
                edge_set.add((min(u, v), max(u, v)))
    segs = [[(nodes[a][0], nodes[a][1]), (nodes[b][0], nodes[b][1])] for a, b in edge_set]
    ax.add_collection(LineCollection(segs, colors=(0.12, 0.12, 0.12, 0.30), linewidths=0.18 if len(quads) > 50000 else 0.38))

    # Boundary outline is emphasized in black.
    bsegs = [[(nodes[a][0], nodes[a][1]), (nodes[b][0], nodes[b][1])] for _, a, b in boundary]
    ax.add_collection(LineCollection(bsegs, colors="black", linewidths=0.9))
    ax.autoscale()
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("x [m]")
    ax.set_ylabel("y [m]")
    ax.set_title(title)
    if len(unique) <= 20:
        # Region labels are useful for the small meshes; omit them for 289+
        # regions to avoid an unreadable preview.
        for attr in unique:
            pts = [(nodes[q[1]][0] + nodes[q[2]][0] + nodes[q[3]][0] + nodes[q[4]][0]) / 4.0 for q in quads if q[0] == attr]
            ys = [(nodes[q[1]][1] + nodes[q[2]][1] + nodes[q[3]][1] + nodes[q[4]][1]) / 4.0 for q in quads if q[0] == attr]
            if pts:
                ax.text(float(np.mean(pts)), float(np.mean(ys)), str(attr), fontsize=9, ha="center", va="center", color="black", bbox={"facecolor": "white", "alpha": 0.55, "edgecolor": "none", "pad": 1.2})
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--geometry", type=Path, default=Path("examples/geometry"))
    args = ap.parse_args()
    jobs = [
        ("single_cell_d10_pitch15.msh", "single_cell_d10_pitch15_quad.msh", "Single cell: d=10 mm, pitch=15 mm"),
        ("hex7_d10_pitch15_side30.msh", "hex7_d10_pitch15_side30_quad.msh", "7-circle hexagonal component: d=10 mm, pitch=15 mm, side=30 mm"),
        ("square17x17_d10_pitch15.msh", "square17x17_d10_pitch15_quad.msh", "17x17 square component: d=10 mm, pitch=15 mm"),
    ]
    for src_name, dst_name, title in jobs:
        src = args.geometry / src_name
        dst = args.geometry / dst_name
        nodes, boundary, triangles = read_gmsh(src)
        out_nodes, out_boundary, quads = convert(nodes, boundary, triangles)
        summary = verify(out_nodes, out_boundary, quads, len(triangles))
        write_gmsh(dst, out_nodes, out_boundary, quads)
        preview = args.geometry / dst_name.replace(".msh", "_preview.png")
        render_preview(preview, out_nodes, out_boundary, quads, title)
        print(dst)
        print(summary)
        print(preview)


if __name__ == "__main__":
    main()
