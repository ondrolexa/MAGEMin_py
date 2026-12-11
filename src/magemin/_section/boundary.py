"""Locate where one phase, or one phase name, appears along a straight segment."""

from dataclasses import dataclass, field

from magemin._section.evaluate import Evaluator, Point, Sample


@dataclass(frozen=True, slots=True)
class Indicator:
    """Something that is either present or absent at a point.

    Attributes:
        key: Phase key (solution model), or an assigned name if `by_name`.
        by_name: Test the assigned names instead of the phase keys.
    """

    key: str
    by_name: bool = False

    def present(self, sample: Sample) -> bool:
        """Whether it is present in `sample`."""
        return self.key in (sample.names if self.by_name else sample.modes)


@dataclass
class Crossing:
    """A boundary point between a point with the indicator and one without.

    Attributes:
        point: The boundary point.
        extra: Points found on the way that gain a phase present at neither end, or
            lose one present at both.
    """

    point: Point
    extra: list[Point] = field(default_factory=list)


def snap(p: Point) -> Point:
    """Round away floating-point noise, so coincident vertices compare equal."""
    return (round(float(p[0]), 10), round(float(p[1]), 10))


def _lerp(a: Point, b: Point, t: float) -> Point:
    return (a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1]))


def solve_crossing(
    ev: Evaluator, a: Point, b: Point, indicator: Indicator, tol: float = 2e-5
) -> Crossing:
    """Find where `indicator` changes between `a` and `b`.

    For a phase, the zero of its mode is extrapolated by secant from the side
    where it is present, falling back to bisection when it does not vanish
    gradually. A name has no mode and is bisected.
    """
    if not indicator.present(ev.sample(a)):
        a, b = b, a
    sa, sb = ev.sample(a), ev.sample(b)
    either, both = sa.modes.keys() | sb.modes.keys(), sa.modes.keys() & sb.modes.keys()
    ttol = min(tol / max(abs(b[0] - a[0]), abs(b[1] - a[1])), 0.25)
    extra: list[Point] = []
    secant = not indicator.by_name
    present = [(0.0, sa.modes[indicator.key])] if secant else []
    lo, hi, t = 0.0, 1.0, 0.25 if secant else 0.5
    for _ in range(40):
        p = _lerp(a, b, t)
        sample = ev.sample(p)
        if sample is not None and not both <= sample.modes.keys() <= either:
            extra.append(p)
        if sample is not None and indicator.present(sample):
            lo = t
            if secant:
                present.append((t, sample.modes[indicator.key]))
        else:
            if secant and t - lo <= 4 * ttol:
                return Crossing(snap(_lerp(a, b, lo)), extra)
            hi = t
        if hi - lo <= ttol:
            break
        t = 0.5 * (lo + hi)
        if len(present) > 1:
            (t0, f0), (t1, f1) = present[-2:]
            if f0 != f1:
                zero = t1 - f1 * (t1 - t0) / (f1 - f0)
                if abs(zero - lo) <= ttol:
                    return Crossing(snap(_lerp(a, b, min(max(zero, lo), hi))), extra)
                if lo < zero < hi:
                    t = zero
    return Crossing(snap(_lerp(a, b, 0.5 * (lo + hi))), extra)
