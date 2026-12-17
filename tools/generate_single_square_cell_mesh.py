#!/usr/bin/env python3
"""Generate a conforming all-quadrilateral MFEM mesh for one square lattice cell.

The outer cell is a 15 mm x 15 mm square.  The material-1 rod is a centered
10 mm x 10 mm square; the surrounding material-2 base occupies the remainder.
A 0.25 mm Cartesian spacing makes the material interface conforming and leaves
60 x 60 quadrilateral elements, with attributes 1 (rod) and 2 (base).
"""
from __future__ import annotations

import argparse
from pathlib import Path


def write_mesh(path: Path, spacing_mm: float = 0.25) -> None:
    outer_mm = 15.0
    rod_mm = 10.0
    n = round(outer_mm / spacing_mm)
    if abs(n * spacing_mm - outer_mm) > 1e-12:
        raise ValueError("spacing must divide 15 mm")
    half = outer_mm / 2.0
    rod_half = rod_mm / 2.0
    coords_mm = [-half + i * spacing_mm for i in range(n + 1)]
    coords_mm[-1] = half
    coords_mm[0] = -half

    # Keep the interface exact after decimal conversion.
    ix_lo = min(range(len(coords_mm)), key=lambda i: abs(coords_mm[i] + rod_half))
    ix_hi = min(range(len(coords_mm)), key=lambda i: abs(coords_mm[i] - rod_half))
    if abs(coords_mm[ix_lo] + rod_half) > 1e-12 or abs(coords_mm[ix_hi] - rod_half) > 1e-12:
        raise ValueError("spacing must align the +/-5 mm rod interface")

    vertices = [(x * 1e-3, y * 1e-3)
                for y in coords_mm for x in coords_mm]

    def vid(i: int, j: int) -> int:
        return j * (n + 1) + i

    elements: list[tuple[int, int, int, int, int]] = []
    for j in range(n):
        for i in range(n):
            attr = 1 if ix_lo <= i < ix_hi and ix_lo <= j < ix_hi else 2
            # Counter-clockwise vertices in MFEM quad ordering.
            elements.append((attr, vid(i, j), vid(i + 1, j),
                             vid(i + 1, j + 1), vid(i, j + 1)))

    # Boundary attributes 1=bottom, 2=right, 3=top, 4=left.
    boundary: list[tuple[int, int, int]] = []
    for i in range(n):
        boundary.append((1, vid(i, 0), vid(i + 1, 0)))
    for j in range(n):
        boundary.append((2, vid(n, j), vid(n, j + 1)))
    for i in range(n - 1, -1, -1):
        boundary.append((3, vid(i + 1, n), vid(i, n)))
    for j in range(n - 1, -1, -1):
        boundary.append((4, vid(0, j + 1), vid(0, j)))

    lines = [
        "MFEM mesh v1.0", "", "dimension", "2", "",
        "elements", str(len(elements)),
    ]
    lines.extend(f"{a} 3 {v0} {v1} {v2} {v3}" for a, v0, v1, v2, v3 in elements)
    lines.extend(["", "boundary", str(len(boundary))])
    lines.extend(f"{a} 1 {v0} {v1}" for a, v0, v1 in boundary)
    lines.extend(["", "vertices", str(len(vertices)), "2"])
    lines.extend(f"{x:.12g} {y:.12g}" for x, y in vertices)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--spacing-mm", type=float, default=0.25)
    args = parser.parse_args()
    write_mesh(args.output, args.spacing_mm)
    print(f"wrote {args.output}")


if __name__ == "__main__":
    main()
