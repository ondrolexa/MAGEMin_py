"""Contour a quantity inside fields of the unit square.

Each field is triangulated and contoured on its own, linearly in every
triangle, so contours stay inside their field and never smear across a
boundary. Nothing here knows about MAGEMin: the values come from the caller.
"""

import math
from collections.abc import Sequence
from dataclasses import dataclass

import shapely
from shapely.geometry import LineString, Polygon

from magemin._section.boundary import snap
from magemin._section.evaluate import Point

# How far inside the field the values of its outline are taken.
_INSET = 1e-4


@dataclass
class Mesh:
    """The triangulation of one field.

    Attributes:
        points: The vertices.
        triangles: Vertex indices of each triangle.
        probes: Where to evaluate each vertex: the vertex itself, or a point
            just inside the field for a vertex on its outline.
    """

    points: list[Point]
    triangles: list[tuple[int, int, int]]
    probes: list[Point]


def triangulate(polygon: Polygon, spacing: float) -> Mesh:
    """Triangulate `polygon`, cut by a square grid of `spacing`.

    The grid is the same for every polygon, and the triangles cover concave and
    thin polygons exactly. The outline is kept in full: a vertex moved off it
    would take its value from the neighbouring field.
    """
    x0, y0, x1, y1 = polygon.bounds
    boxes = [
        shapely.box(i * spacing, j * spacing, (i + 1) * spacing, (j + 1) * spacing)
        for i in range(math.floor(x0 / spacing), math.ceil(x1 / spacing))
        for j in range(math.floor(y0 / spacing), math.ceil(y1 / spacing))
    ]
    parts = shapely.get_parts(shapely.intersection(polygon, boxes))
    parts = [
        g
        for g in shapely.get_parts(parts)
        if isinstance(g, Polygon) and not g.is_empty and g.area > 1e-12
    ]
    index: dict[Point, int] = {}
    points: list[Point] = []
    triangles = []
    for triangle in shapely.get_parts(shapely.constrained_delaunay_triangles(parts)):
        corners = []
        for xy in triangle.exterior.coords[:3]:
            key = snap(xy)
            if key not in index:
                index[key] = len(points)
                points.append(key)
            corners.append(index[key])
        if len(set(corners)) == 3:
            triangles.append(tuple(corners))
    outline = polygon.boundary
    shapely.prepare(outline)
    probes = list(points)
    moved = set()
    on_outline = shapely.dwithin(outline, shapely.points(points), 1e-8) if points else []
    for triangle in triangles:
        # A triangle lies inside the polygon, so its middle shows the way in.
        cx = sum(points[i][0] for i in triangle) / 3
        cy = sum(points[i][1] for i in triangle) / 3
        for i in triangle:
            if on_outline[i] and i not in moved:
                x, y = points[i]
                t = min(_INSET / (math.hypot(cx - x, cy - y) or 1.0), 0.5)
                probes[i] = snap((x + t * (cx - x), y + t * (cy - y)))
                moved.add(i)
    return Mesh(points, triangles, probes)


def _crossing(a: Point, b: Point, va: float, vb: float, level: float) -> Point:
    """Where the value is `level` on the edge a-b; the same from either side."""
    if b < a:
        a, b, va, vb = b, a, vb, va
    t = (level - va) / (vb - va)
    return snap((a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])))


def contour_lines(
    meshes: Sequence[Mesh], values: Sequence[Sequence[float | None]], level: float
) -> list[list[Point]]:
    """Return the polylines at `level`, joined within each mesh.

    Triangles with a missing value are skipped.
    """
    lines = []
    for mesh, mesh_values in zip(meshes, values, strict=True):
        segments = []
        for triangle in mesh.triangles:
            if any(mesh_values[i] is None for i in triangle):
                continue
            ends = []
            for k in range(3):
                i, j = triangle[k], triangle[(k + 1) % 3]
                va, vb = mesh_values[i], mesh_values[j]
                if (va >= level) != (vb >= level):
                    ends.append(_crossing(mesh.points[i], mesh.points[j], va, vb, level))
            if len(ends) == 2 and ends[0] != ends[1]:
                segments.append(tuple(sorted(ends)))
        if segments:
            merged = shapely.line_merge(shapely.multilinestrings([LineString(s) for s in segments]))
            lines += [list(g.coords) for g in shapely.get_parts(merged)]
    return lines


def _clip(corners: list[tuple[Point, float]], level: float, sign: int) -> list:
    """Keep the part of a polygon with `sign * (value - level) >= 0`."""
    out = []
    for k, (p, v) in enumerate(corners):
        q, w = corners[(k + 1) % len(corners)]
        inside, next_inside = sign * (v - level) >= 0, sign * (w - level) >= 0
        if inside:
            out.append((p, v))
        if inside != next_inside:
            out.append((_crossing(p, q, v, w, level), level))
    return out


def contour_bands(
    meshes: Sequence[Mesh],
    values: Sequence[Sequence[float | None]],
    low: float,
    high: float,
) -> list[Polygon]:
    """Return the areas where the value lies between `low` and `high`."""
    areas = []
    for mesh, mesh_values in zip(meshes, values, strict=True):
        pieces = []
        for triangle in mesh.triangles:
            if any(mesh_values[i] is None for i in triangle):
                continue
            corners = [(mesh.points[i], mesh_values[i]) for i in triangle]
            corners = _clip(_clip(corners, low, 1), high, -1)
            if len(corners) >= 3:
                piece = Polygon([p for p, _ in corners])
                if piece.area > 1e-12:
                    pieces.append(piece)
        if pieces:
            union = shapely.union_all(pieces)
            areas += [g for g in shapely.get_parts(union) if isinstance(g, Polygon)]
    return areas


def nice_levels(low: float, high: float, n: int) -> list[float]:
    """Return about `n` round values strictly between `low` and `high`, never zero.

    Steps are 1, 2, 2.5 or 5 times a power of ten; the one giving the number of
    levels closest to `n` is taken, the larger one if two are as close.
    """
    if not high - low > 1e-9 * max(abs(low), abs(high), 1.0):
        return []
    exponent = math.floor(math.log10((high - low) / (n + 1)))
    margin = 1e-9 * (high - low)
    best: list[float] = []
    steps = [(m, e) for e in range(exponent - 1, exponent + 2) for m in (1, 2, 2.5, 5)]
    for mantissa, e in steps:
        step = mantissa * 10.0**e
        first, last = math.floor(low / step), math.ceil(high / step)
        levels = [round(k * step, 2 - e) for k in range(first, last + 1) if k != 0]
        levels = [x for x in levels if low + margin < x < high - margin]
        if levels and (not best or abs(len(levels) - n) <= abs(len(best) - n)):
            best = levels
    return best
