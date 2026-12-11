"""Build a pseudosection: a planar partition of the unit square into fields.

Each phase gets its own boundary curve: a lattice triangle has the phase at 0
or 2 of its edges' crossings, so curves never need to be joined at artificial
junctions. The curves are then intersected, and the fields are what they enclose.
Do not join boundaries by whole-assemblage differences between samples: that
produces zigzags and artificial junctions.
"""

import time
from collections import Counter
from dataclasses import replace

import numpy as np
import shapely
from scipy.spatial import Delaunay
from shapely.geometry import LineString, Polygon

from magemin._section.boundary import Indicator, snap, solve_crossing
from magemin._section.evaluate import Evaluator, Model, Point, Sample
from magemin._section.geometry import Boundary, Field, Section, neighbours
from magemin._section.linework import Linework
from magemin._section.quality import QUALITY, Quality
from magemin._section.report import build_report
from magemin.errors import MAGEMinComputeError


def numbered(section: Section) -> list[tuple[int, Field]]:
    """Number the distinct assemblages, largest field first; the same one keeps its number."""
    numbers: dict[tuple[str, ...], int] = {}
    out = []
    for f in sorted(section.fields, key=lambda f: -f.polygon.area):
        out.append((numbers.setdefault(f.assemblage, len(numbers) + 1), f))
    return out


def _edges(tri: Delaunay) -> set[tuple[int, int]]:
    out = set()
    for a, b, c in tri.simplices.tolist():
        out.update({tuple(sorted(e)) for e in ((a, b), (b, c), (c, a))})
    return out


def _lattice(resolution: int) -> list[Point]:
    axis = np.linspace(0.0, 1.0, resolution + 1).tolist()
    points = []
    for j, v in enumerate(axis):
        # Offset every other row to avoid the degeneracies of a square lattice.
        shift = 0.5 / resolution if j % 2 else 0.0
        row = [u + shift for u in axis if 0.0 < u + shift < 1.0]
        points += [snap((u, v)) for u in sorted({0.0, 1.0, *row})]
    return points


def _despeckle(ev: Evaluator, points: list[Point], tri: Delaunay, step: float = 1e-3) -> int:
    """Re-check points holding a phase that all their neighbours disagree about."""
    neighbours = [set() for _ in points]
    for i, j in _edges(tri):
        neighbours[i].add(j)
        neighbours[j].add(i)
    suspects = []
    for i, p in enumerate(points):
        mine = ev.sample(p).modes.keys()
        around = [ev.sample(points[j]).modes.keys() for j in neighbours[i]]
        odd = [k for k in mine if not any(k in other for other in around)]
        odd += [k for k in set.intersection(*map(set, around)) if k not in mine]
        if odd:
            suspects.append((p, odd))
    fixed = 0
    for p, odd in suspects:
        offsets = [
            (min(max(p[0] + du, 0), 1), min(max(p[1] + dv, 0), 1))
            for du, dv in ((step, 0), (-step, 0), (0, step), (0, -step))
        ]
        near = [s for s in ev.map(ev.sample, offsets) if s is not None]
        for k in odd:
            has = k in ev.sample(p).modes
            if sum((k in s.modes) != has for s in near) > len(near) / 2:
                ev.cache[p] = next(s for s in near if (k in s.modes) != has)
                fixed += 1
                break
    return fixed


def _indicators(samples: list[Sample]) -> list[Indicator]:
    """One indicator per phase, plus one per name of a model that goes by several."""
    keys = sorted({k for s in samples for k in s.modes})
    names = {n for s in samples for n in s.names}
    # A name needs its own curve if it is not simply the phase it is named after:
    # either it is no model key (`hem`), or its model also goes by another name.
    renamed = {n for n in names if n not in keys}
    renamed |= {n for s in samples for n in s.modes.keys() - s.names if n in names}
    return [Indicator(k) for k in keys] + [Indicator(n, True) for n in sorted(renamed)]


def _curves(ev: Evaluator, resolution: int, tol: float) -> tuple[list[Point], int, dict]:
    """Solve, for every indicator, the segments of its boundary in each triangle."""
    points = _lattice(resolution)
    known = set(points)
    crossings: dict = {}
    despeckled = 0
    for attempt in range(4):
        ev.map(ev.sample, points)
        # A failed point is dropped; its neighbours then cover its place.
        points = [p for p in points if ev.sample(p) is not None]
        if len(points) < 3:
            raise MAGEMinComputeError("no stable assemblage could be computed in this section")
        tri = Delaunay(points)
        if attempt == 0:
            despeckled = _despeckle(ev, points, tri)
        indicators = _indicators([ev.sample(p) for p in points])
        todo = []
        for i, j in _edges(tri):
            a, b = sorted((points[i], points[j]))
            for ind in indicators:
                differs = ind.present(ev.sample(a)) != ind.present(ev.sample(b))
                if differs and (a, b, ind) not in crossings:
                    todo.append((a, b, ind))
        solved = ev.map(lambda e: solve_crossing(ev, *e, tol=tol), todo)
        crossings.update(zip(todo, solved, strict=True))
        # Bands of a phase seen only between the points get a point of their own.
        new = {}
        for (a, b, _), crossing in zip(todo, solved, strict=True):
            for p in crossing.extra:
                if min(np.hypot(p[0] - q[0], p[1] - q[1]) for q in (a, b)) > 0.1 / resolution:
                    new[snap(p)] = True
        new = [p for p in new if p not in known]
        if not new or attempt == 3:
            break
        known.update(new)
        points += new
    segments: dict[Indicator, list] = {}
    for simplex in tri.simplices.tolist():
        corners = [points[i] for i in simplex]
        for ind in indicators:
            hits = []
            for k in range(3):
                a, b = sorted((corners[k], corners[(k + 1) % 3]))
                if (a, b, ind) in crossings:
                    hits.append(crossings[a, b, ind].point)
            if len(hits) == 2 and hits[0] != hits[1]:
                segments.setdefault(ind, []).append(tuple(hits))
    return points, despeckled, segments


def _chains(segments: list) -> list[list[Point]]:
    """Chain segments into arcs running between junctions."""
    adjacent: dict[Point, list[Point]] = {}
    for a, b in segments:
        adjacent.setdefault(a, []).append(b)
        adjacent.setdefault(b, []).append(a)
    seen: set[frozenset] = set()
    arcs = []
    # Open arcs start at junctions; whatever is left over is a closed loop.
    starts = [p for p in adjacent if len(adjacent[p]) != 2] + list(adjacent)
    for start in starts:
        for nxt in adjacent[start]:
            if frozenset((start, nxt)) in seen:
                continue
            arc = [start, nxt]
            seen.add(frozenset((start, nxt)))
            while len(adjacent[arc[-1]]) == 2 and arc[-1] != start:
                a, b = adjacent[arc[-1]]
                step = b if a == arc[-2] else a
                if frozenset((arc[-1], step)) in seen:
                    break
                seen.add(frozenset((arc[-1], step)))
                arc.append(step)
            arcs.append(arc)
    return arcs


def _refine_segment(
    ev: Evaluator,
    a: Point,
    b: Point,
    ind: Indicator,
    quality: Quality,
    depth: int = 0,
) -> list[Point]:
    """Return solved points strictly between boundary vertices `a` and `b`."""
    dx, dy = b[0] - a[0], b[1] - a[1]
    length = float(np.hypot(dx, dy))
    if quality.min_segment is None or length < quality.min_segment or depth > 3:
        return []
    mx, my = 0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])
    nx, ny = -dy / length, dx / length
    h = 0.12 * length
    p = (mx - h * nx, my - h * ny)
    q = (mx + h * nx, my + h * ny)
    if not all(0.0 <= c <= 1.0 for c in (*p, *q)):
        return []
    sp, sq = ev.sample(p), ev.sample(q)
    if sp is None or sq is None or ind.present(sp) == ind.present(sq):
        return []
    m = solve_crossing(ev, p, q, ind, tol=quality.tol).point
    if abs((m[0] - mx) * nx + (m[1] - my) * ny) < quality.flat:
        return [m]
    return [
        *_refine_segment(ev, a, m, ind, quality, depth + 1),
        m,
        *_refine_segment(ev, m, b, ind, quality, depth + 1),
    ]


def _linework(ev: Evaluator, segments: dict, quality: Quality) -> tuple[list, int]:
    """Refine every curve and lay them down so that near-coincident ones share a path."""
    jobs = [(ind, arc) for ind, segs in segments.items() for arc in _chains(segs)]

    def refine(job: tuple) -> list[Point]:
        ind, arc = job
        out = [arc[0]]
        for a, b in zip(arc, arc[1:], strict=False):
            out += [*_refine_segment(ev, a, b, ind, quality), b]
        if out[0] != out[-1]:
            out = list(LineString(out).simplify(quality.simplify).coords)
        return out

    curves = list(zip(ev.map(refine, jobs), jobs, strict=True))
    # Phase curves first, longest first, so that name curves yield to them.
    curves.sort(key=lambda c: (c[1][0].by_name, -LineString(c[0]).length))
    work = Linework(quality.width)
    frame = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0), (0.0, 0.0)]
    work.add(frame)
    for line, _ in curves:
        work.add(line)
    return work.segments(), work.snapped


def _probes(face: Polygon) -> list[Point]:
    """Points spread over a face: its widest spot and the middles of a few cuts."""
    x0, y0, x1, y1 = face.bounds
    out = [shapely.maximum_inscribed_circle(face, tolerance=1e-5).coords[0]]
    for fraction in (0.2, 0.4, 0.6, 0.8):
        x, y = x0 + fraction * (x1 - x0), y0 + fraction * (y1 - y0)
        for cut in (LineString([(x0, y), (x1, y)]), LineString([(x, y0), (x, y1)])):
            parts = shapely.get_parts(face.intersection(cut))
            out += [g.interpolate(0.5, normalized=True).coords[0] for g in parts if g.length > 0]
    return [snap(np.clip(p, 0, 1)) for p in out]


def _fields(ev: Evaluator, segments: list, points: list[Point], width: float) -> list[Field]:
    """Polygonize the linework, name each face, and merge equal neighbours."""
    noded = shapely.get_parts(shapely.union_all([LineString(s) for s in segments]))
    faces = list(shapely.get_parts(shapely.polygonize(noded)))
    probes = [_probes(face) for face in faces]
    ev.map(ev.sample, [p for group in probes for p in group])
    tree = shapely.STRtree(shapely.points(points))
    labels = []
    for face, group in zip(faces, probes, strict=True):
        inside = [points[i] for i in tree.query(face, predicate="contains")]
        # Points far from the boundary are the most trustworthy, so they weigh more.
        votes: Counter = Counter()
        for p in [*group, *inside]:
            if sample := ev.sample(p):
                label = (sample.names, frozenset(sample.modes))
                votes[label] += face.boundary.distance(shapely.Point(p))
        labels.append(votes.most_common(1)[0][0] if votes else None)
    shared = neighbours(faces)
    parent = list(range(len(faces)))

    def find(i: int) -> int:
        while parent[i] != i:
            parent[i] = i = parent[parent[i]]
        return i

    # Faces too thin to draw join the neighbour with the longest common edge.
    for i, face in enumerate(faces):
        if labels[i] is None or 2 * face.area / face.length < 0.25 * width:
            near = [
                (line.length, j if a == i else a) for (a, j), line in shared.items() if i in (a, j)
            ]
            if near:
                j = max(near)[1]
                labels[i] = labels[find(j)]
                parent[find(i)] = find(j)
    for i, j in shared:
        if labels[find(i)] == labels[find(j)]:
            parent[find(i)] = find(j)
    groups: dict[int, list[int]] = {}
    for i in range(len(faces)):
        groups.setdefault(find(i), []).append(i)
    out = []
    for root, members in groups.items():
        # A face without a usable sample or neighbour stays, as an unresolved field.
        names, models = labels[root] or ((), ())
        polygon = shapely.union_all([faces[i] for i in members])
        for part in shapely.get_parts(polygon):
            out.append(
                Field(tuple(sorted(names)), tuple(sorted(models)), shapely.orient_polygons(part))
            )
    return out


def _boundaries(fields: list[Field]) -> list[Boundary]:
    out = []
    for (i, j), shared in neighbours([f.polygon for f in fields]).items():
        lines = [g for g in shapely.get_parts(shared) if g.length > 0]
        merged = shapely.line_merge(shapely.multilinestrings(lines))
        name_only = fields[i].models == fields[j].models
        out += [Boundary(list(g.coords), name_only) for g in shapely.get_parts(merged)]
    return out


def build_section(
    model: Model,
    *,
    quality: str | Quality = "normal",
    resolution: int | None = None,
    tol: float | None = None,
    flat: float | None = None,
    width: float | None = None,
    max_workers: int = 8,
) -> Section:
    """Build the pseudosection of `model` over the unit square.

    Args:
        model: Maps (u, v) to the stable phases.
        quality: `"draft"` for a quick first view, `"normal"`, `"publication"`
            for finer geometry, or a `Quality`.
        resolution: Overrides the preset. A field smaller than the lattice
            spacing that no boundary solve runs into is missed.
        tol: Overrides the preset.
        flat: Overrides the preset.
        width: Overrides the preset.
        max_workers: Threads used to evaluate the model.

    Returns:
        The fields, their boundaries and a build report.

    Raises:
        ValueError: If `quality` is not a known preset.
    """
    if isinstance(quality, str) and quality not in QUALITY:
        raise ValueError(f"unknown quality {quality!r}, use one of {', '.join(QUALITY)}")
    name = quality if isinstance(quality, str) else "custom"
    overrides = {"resolution": resolution, "tol": tol, "flat": flat, "width": width}
    q = replace(
        QUALITY[quality] if isinstance(quality, str) else quality,
        **{key: value for key, value in overrides.items() if value is not None},
    )
    start = time.perf_counter()
    ev = Evaluator(model, max_workers)
    try:
        points, despeckled, segments = _curves(ev, q.resolution, q.tol)
        lines, snapped = _linework(ev, segments, q)
        fields = _fields(ev, lines, points, q.width)
        boundaries = _boundaries(fields)
        report = build_report(fields, ev, q.width)
        report.update(
            quality=name,
            lattice_points=len(points),
            despeckled_points=despeckled,
            snapped_vertices=snapped,
            seconds=round(time.perf_counter() - start, 1),
        )
    finally:
        ev.close()
    return Section(fields, boundaries, report)
