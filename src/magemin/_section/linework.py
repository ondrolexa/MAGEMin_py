"""Assemble polylines so that curves closer than a given width share their path."""

import numpy as np

from magemin._section.boundary import snap
from magemin._section.evaluate import Point


class Linework:
    """Polylines with the rule that nothing runs closer than `width` without touching."""

    def __init__(self, width: float) -> None:
        """Start empty; `width` is the narrowest field that is kept."""
        self.width = width
        self.lines: list[list[Point]] = []
        self.snapped = 0

    def _segments(self) -> tuple[np.ndarray, np.ndarray, list[tuple[int, int]]]:
        a, b, where = [], [], []
        for i, line in enumerate(self.lines):
            a += line[:-1]
            b += line[1:]
            where += [(i, k) for k in range(len(line) - 1)]
        return np.array(a), np.array(b), where

    def _attach(self, p: Point) -> Point:
        """Move `p` onto existing linework if it is within `width` of it."""
        if not self.lines:
            return p
        a, b, where = self._segments()
        d = b - a
        t = np.clip(((p - a) * d).sum(1) / np.maximum((d * d).sum(1), 1e-30), 0, 1)
        near = a + t[:, None] * d
        k = int(np.argmin(np.hypot(*(near - p).T)))
        if np.hypot(*(near[k] - p)) >= self.width:
            return p
        self.snapped += 1
        for end in (tuple(a[k].tolist()), tuple(b[k].tolist())):
            if np.hypot(end[0] - p[0], end[1] - p[1]) < self.width:
                return end
        q = snap(near[k])
        i, j = where[k]
        self.lines[i].insert(j + 1, q)
        return q

    def add(self, line: list[Point]) -> None:
        """Add a polyline, snapping it and the existing ones to each other."""
        out = [self._attach(p) for p in line]
        # Existing vertices lying close to the new line become shared with it.
        vertices = np.array(sorted({p for old in self.lines for p in old}))
        if len(vertices):
            shared = [out[0]]
            for a, b in zip(out, out[1:], strict=False):
                d = np.subtract(b, a)
                length2 = float(d @ d)
                if length2 > 0:
                    t = (vertices - a) @ d / length2
                    away = np.hypot(*(vertices - a - t[:, None] * d).T)
                    margin = self.width / length2**0.5
                    hit = np.nonzero((away < self.width) & (t > margin) & (t < 1 - margin))[0]
                    shared += [tuple(vertices[k].tolist()) for k in hit[np.argsort(t[hit])]]
                shared.append(b)
            out = shared
        out = [p for i, p in enumerate(out) if i == 0 or p != out[i - 1]]
        if len(out) > 1:
            self.lines.append(out)

    def segments(self) -> list[tuple[Point, Point]]:
        """Every distinct segment."""
        unique = {}
        for line in self.lines:
            for a, b in zip(line, line[1:], strict=False):
                if a != b:
                    unique[frozenset((a, b))] = (a, b)
        return list(unique.values())
