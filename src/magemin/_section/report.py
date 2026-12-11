"""Quality and cost figures of a built pseudosection."""

from collections import Counter

import numpy as np
import shapely

from magemin._section.boundary import snap
from magemin._section.evaluate import Evaluator
from magemin._section.geometry import Field, neighbours
from magemin._section.rules import _is_clean_boundary


def _smoothness(fields: list[Field]) -> dict:
    """Count boundary arcs, the short ones, and corners sharper than 0.5 rad inside arcs."""
    frame = shapely.box(0, 0, 1, 1).exterior.buffer(1e-8)
    lines = shapely.union_all([f.polygon.boundary for f in fields]).difference(frame)
    arcs = shapely.get_parts(shapely.line_merge(lines))
    turns = 0
    for arc in arcs:
        d = np.diff(np.asarray(arc.coords), axis=0)
        d = d[np.hypot(*d.T) > 1e-6]
        angle = np.arctan2(d[:, 1], d[:, 0])
        turns += int((np.abs((np.diff(angle) + np.pi) % (2 * np.pi) - np.pi) > 0.5).sum())
    return {
        "arcs": len(arcs),
        "short_arcs": sum(a.length < 0.01 for a in arcs),
        "sharp_turns": turns,
    }


def _changes_nearby(ev: Evaluator, fields: tuple[Field, Field], line, reach: float) -> bool:
    """Whether the model really goes from one field to the other within `reach`."""
    wanted = {frozenset(f.models) for f in fields}
    hits = 0
    for fraction in (0.3, 0.5, 0.7):
        before, at, after = (
            np.array(line.interpolate(fraction + d, normalized=True).coords[0])
            for d in (-0.02, 0.0, 0.02)
        )
        normal = np.array([before[1] - after[1], after[0] - before[0]])
        normal /= max(np.linalg.norm(normal), 1e-12)
        found = set()
        for sign in (-1, 1):
            sample = ev.sample(snap(np.clip(at + sign * reach * normal, 0, 1)))
            found.add(None if sample is None else frozenset(sample.modes))
        hits += found == wanted
    return hits >= 2


def build_report(fields: list[Field], ev: Evaluator, width: float) -> dict:
    """Check the finished partition against the model and the one-phase rule."""
    breaks = unexplained = names_only = 0
    shared = neighbours([f.polygon for f in fields])
    pairs = {k: v for k, v in shared.items() if v.length > 0.004}
    for i, j in pairs:
        a, b = set(fields[i].models), set(fields[j].models)
        names_only += a == b
        if a != b and not _is_clean_boundary(tuple(a), tuple(b)):
            # Either side of a collapsed thin field, or a direct jump, shows up close by.
            line = max(shapely.get_parts(pairs[i, j]), key=lambda g: g.length)
            breaks += 1
            unexplained += not _changes_nearby(ev, (fields[i], fields[j]), line, 2 * width)
    wrong = 0
    for f in fields:
        rep = shapely.maximum_inscribed_circle(f.polygon, tolerance=1e-4).coords[0]
        sample = ev.sample(snap(rep))
        wrong += sample is None or sample.names != frozenset(f.assemblage)
    counts = Counter(f.assemblage for f in fields)
    return {
        **_smoothness(fields),
        "fields": len(fields),
        "repeated_assemblages": sum(1 for c in counts.values() if c > 1),
        "neighbour_pairs": len(pairs),
        "pairs_differing_only_in_names": names_only,
        "pairs_breaking_one_phase_rule": breaks,
        "of_which_unexplained": unexplained,
        "fields_disagreeing_with_recheck": wrong,
        "covered_area": round(sum(f.polygon.area for f in fields), 6),
        "unresolved_fields": sum(not f.models for f in fields),
        "failed_points": sum(1 for s in ev.cache.values() if s is None),
        "evaluations": len(ev.cache),
    }
