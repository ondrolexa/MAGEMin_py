"""Mappings from the unit square to the physical axes of a section.

`u` is always the horizontal and `v` the vertical axis: pressure is plotted
vertically and temperature horizontally whenever they are present.
"""

from collections.abc import Callable, Sequence
from dataclasses import dataclass
from typing import Literal

from magemin.bulk_rocks import BulkRock
from magemin.core import Point
from magemin.errors import BulkCompositionError, MAGEMinComputeError


@dataclass(frozen=True, slots=True)
class AxisMapping:
    """Maps normalized `(u, v)` in the unit square to a `Point`.

    Attributes:
        kind: `"PT"`, `"PX"`, `"TX"` or `"custom"`.
        names: Short names of the horizontal and vertical axes.
        labels: Axis titles.
        ranges: Physical `(min, max)` of the horizontal and vertical axes.
        fixed: The held-fixed parameter as `(name, value, description)`, or None.
        to_point: Builds a `Point` for normalized coordinates `u`, `v`.
    """

    kind: str
    names: tuple[str, str]
    labels: tuple[str, str]
    ranges: tuple[tuple[float, float], tuple[float, float]]
    fixed: tuple[str, float, str] | None
    to_point: Callable[[float, float], Point] | None


_P_LABEL, _T_LABEL = "Pressure (kbar)", "Temperature (°C)"
_X_LABEL = "X"


def _scale(limits: tuple[float, float], u: float) -> float:
    return limits[0] + u * (limits[1] - limits[0])


def _resolve_bulk_for_interpolation(
    bulk_a: Sequence[float] | BulkRock,
    bulk_b: Sequence[float] | BulkRock,
    sys_in: Literal["mol", "wt"] | None,
) -> tuple[tuple[float, ...], tuple[float, ...], Literal["mol", "wt"]]:
    """Resolve two bulk-composition end-members to plain value tuples + sys_in."""
    if isinstance(bulk_a, BulkRock) and isinstance(bulk_b, BulkRock):
        if bulk_a.database != bulk_b.database or bulk_a.oxides != bulk_b.oxides:
            raise BulkCompositionError(
                f"bulk_a ({bulk_a.name!r}, database {bulk_a.database!r}, oxides "
                f"{bulk_a.oxides}) and bulk_b ({bulk_b.name!r}, database "
                f"{bulk_b.database!r}, oxides {bulk_b.oxides}) must share the same "
                "database and oxide order"
            )
        if sys_in is None:
            if bulk_a.sys_in != bulk_b.sys_in:
                raise BulkCompositionError(
                    f"bulk_a and bulk_b have different sys_in ({bulk_a.sys_in!r} vs "
                    f"{bulk_b.sys_in!r}); pass sys_in explicitly to resolve the mismatch"
                )
            sys_in = bulk_a.sys_in
        return bulk_a.values, bulk_b.values, sys_in

    values_a = bulk_a.values if isinstance(bulk_a, BulkRock) else tuple(bulk_a)
    values_b = bulk_b.values if isinstance(bulk_b, BulkRock) else tuple(bulk_b)
    if len(values_a) != len(values_b):
        raise BulkCompositionError(
            f"bulk_a has {len(values_a)} values but bulk_b has {len(values_b)}"
        )
    if sys_in is None:
        raise MAGEMinComputeError(
            "sys_in is required ('mol' or 'wt') when bulk_a/bulk_b are not both BulkRock instances"
        )
    return values_a, values_b, sys_in


def interpolate_bulk(
    values_a: Sequence[float], values_b: Sequence[float], x: float
) -> tuple[float, ...]:
    """Linearly interpolate between two bulk-composition value sequences.

    Args:
        values_a: Values at `x == 0`.
        values_b: Values at `x == 1`.
        x: Interpolation fraction, typically in `[0, 1]`.

    Returns:
        Per-oxide interpolated values, `a + x * (b - a)`.
    """
    return tuple(a + x * (b - a) for a, b in zip(values_a, values_b, strict=True))


def pt_mapping(
    P: tuple[float, float],
    T: tuple[float, float],
    bulk: Sequence[float] | BulkRock,
    sys_in: Literal["mol", "wt"] | None,
    **options: object,
) -> AxisMapping:
    """P-T section: temperature is horizontal, pressure vertical."""

    def to_point(u: float, v: float) -> Point:
        return Point(P=_scale(P, v), T=_scale(T, u), bulk=bulk, sys_in=sys_in, **options)

    return AxisMapping("PT", ("T", "P"), (_T_LABEL, _P_LABEL), (T, P), None, to_point)


def px_mapping(
    P: tuple[float, float],
    T: float,
    bulk_a: Sequence[float] | BulkRock,
    bulk_b: Sequence[float] | BulkRock,
    sys_in: Literal["mol", "wt"] | None,
    **options: object,
) -> AxisMapping:
    """P-X section: composition is horizontal, pressure vertical."""
    a, b, unit = _resolve_bulk_for_interpolation(bulk_a, bulk_b, sys_in)

    def to_point(u: float, v: float) -> Point:
        bulk = interpolate_bulk(a, b, u)
        return Point(P=_scale(P, v), T=T, bulk=bulk, sys_in=unit, **options)

    fixed = ("T", T, f"T = {T:g} °C")
    return AxisMapping("PX", ("X", "P"), (_X_LABEL, _P_LABEL), ((0.0, 1.0), P), fixed, to_point)


def tx_mapping(
    P: float,
    T: tuple[float, float],
    bulk_a: Sequence[float] | BulkRock,
    bulk_b: Sequence[float] | BulkRock,
    sys_in: Literal["mol", "wt"] | None,
    **options: object,
) -> AxisMapping:
    """T-X section: temperature is horizontal, composition vertical."""
    a, b, unit = _resolve_bulk_for_interpolation(bulk_a, bulk_b, sys_in)

    def to_point(u: float, v: float) -> Point:
        bulk = interpolate_bulk(a, b, v)
        return Point(P=P, T=_scale(T, u), bulk=bulk, sys_in=unit, **options)

    fixed = ("P", P, f"P = {P:g} kbar")
    return AxisMapping("TX", ("T", "X"), (_T_LABEL, _X_LABEL), (T, (0.0, 1.0)), fixed, to_point)
