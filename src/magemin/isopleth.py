"""Isopleth definitions, reusable between pseudosections, and their contour data."""

from __future__ import annotations

import dataclasses
from collections.abc import Callable, Sequence
from dataclasses import dataclass

from magemin.results import EquilibriumResult

__all__ = ["ContourLine", "Contours", "Isopleth"]

_Points = tuple[tuple[float, float], ...]

_MODES = {"mode": "mode (mol)", "mode_wt": "wt. fraction", "mode_vol": "vol. fraction"}
# Compositional quantities named as `prefix:name`.
_PREFIXES = ("em", "sf", "var", "apfu")
_LINESTYLES = ("-", "--", ":", "-.")
# The whole-rock quantities: every numeric attribute of a result.
_WHOLE_ROCK = frozenset(f.name for f in dataclasses.fields(EquilibriumResult) if f.type == "float")


@dataclass(frozen=True)
class Isopleth:
    """What to contour on a pseudosection, and how to draw it.

    The definition does not belong to any section, so one list of isopleths can
    be drawn on several: `ps.plot(isopleths=[...])`.

    Give at most one of `n`, `value` and `between`; with none of them, about
    five contours are drawn.

    Values are in MAGEMin's units, so phase amounts are fractions of 1.

    Attributes:
        phase: Mineral name as in assemblages (`"pl"`) or solution model
            (`"fsp"`); None for a whole-rock quantity. Coexisting phases that
            match are added up for amounts, and the most abundant one gives the
            composition.
        quantity: With a `phase`: `"mode"` (molar fraction), `"mode_wt"`,
            `"mode_vol"`, `"em:<end-member>"`, `"sf:<site fraction>"`,
            `"var:<compositional variable>"`, `"apfu:<element>"` or `"mg#"`
            (Mg / (Mg + Fe) in atoms per formula unit), or a function of the
            phase and the `EquilibriumResult`. Without: a numeric attribute of
            `EquilibriumResult` such as `"rho"`, `"vp"` or `"frac_m_vol"`, or a
            function of the result. Functions return a number or None.
        n: Number of contours to aim for, at round values inside the range of
            the section; zero is never one of them.
        value: One value to contour, or several.
        between: A `(low, high)` range, shaded instead of contoured.
        color: A CSS colour name or `"#rrggbb"`; None takes the next of
            `Style.isopleth_colors`.
        linestyle: `"-"`, `"--"`, `":"` or `"-."`.
        linewidth: In points; None follows `Style.line_width`.
        alpha: Opacity of the shading of `between`.
        label: Name in legends and hover texts, instead of the default.
        fmt: Format of the values on contours, e.g. `"{:.2f}"`.

    Example:
        >>> Isopleth("g", "mode_vol", n=5)  # doctest: +SKIP
        >>> Isopleth("mu", "apfu:Si", between=(3.1, 3.2))  # doctest: +SKIP
    """

    phase: str | None = None
    quantity: str | Callable = "mode"
    n: int | None = None
    value: float | Sequence[float] | None = None
    between: tuple[float, float] | None = None
    color: str | None = None
    linestyle: str = "-"
    linewidth: float | None = None
    alpha: float = 0.3
    label: str | None = None
    fmt: str = "{:g}"

    def __post_init__(self) -> None:
        """Check the definition and make its sequences immutable."""
        if sum(x is not None for x in (self.n, self.value, self.between)) > 1:
            raise ValueError("give only one of n, value and between")
        if self.n is not None and (not isinstance(self.n, int) or self.n < 1):
            raise ValueError(f"n is a number of contours (a positive int), got {self.n!r}")
        if self.value is not None:
            values = self.value if isinstance(self.value, Sequence) else (self.value,)
            if not values:
                raise ValueError("value must not be empty")
            object.__setattr__(self, "value", tuple(sorted(float(v) for v in values)))
        if self.between is not None:
            low, high = self.between
            if not low < high:
                raise ValueError(f"between must be (low, high) with low < high, got {self.between}")
            object.__setattr__(self, "between", (float(low), float(high)))
        if self.linestyle not in _LINESTYLES:
            raise ValueError(f"linestyle must be one of {_LINESTYLES}, got {self.linestyle!r}")
        if not callable(self.quantity):
            self._check_quantity()

    def _check_quantity(self) -> None:
        quantity = self.quantity
        if self.phase is None:
            if quantity not in _WHOLE_ROCK:
                raise ValueError(
                    f"unknown whole-rock quantity {quantity!r} (give a phase for "
                    f"phase quantities), use one of {', '.join(sorted(_WHOLE_ROCK))}"
                )
            return
        prefix, _, name = quantity.partition(":")
        if quantity not in (*_MODES, "mg#") and not (prefix in _PREFIXES and name):
            options = ", ".join((*_MODES, "mg#", *(f"{p}:<name>" for p in _PREFIXES)))
            raise ValueError(f"unknown phase quantity {quantity!r}, use one of {options}")

    @property
    def title(self) -> str:
        """Name used in legends: `label`, or one made from phase and quantity."""
        if self.label is not None:
            return self.label
        if callable(self.quantity):
            name = getattr(self.quantity, "__name__", "<lambda>")
            name = "custom" if name == "<lambda>" else name
        else:
            prefix, _, rest = self.quantity.partition(":")
            name = _MODES.get(self.quantity, rest or prefix)
            name = {"mg#": "Mg#"}.get(name, name)
            if prefix == "apfu":
                name = f"{name} (apfu)"
        return f"{self.phase} {name}" if self.phase else name


@dataclass(frozen=True, slots=True)
class ContourLine:
    """One piece of a contour.

    Attributes:
        level: The value along the line.
        points: The polyline, as `(horizontal, vertical)` pairs in physical units.
    """

    level: float
    points: _Points


@dataclass(frozen=True, slots=True)
class Contours:
    """An `Isopleth` evaluated on one section; see `Pseudosection.contours`.

    Attributes:
        isopleth: The definition.
        levels: The contoured values; empty for a `between` range.
        lines: The contour lines. Each lies within one field.
        bands: The areas of a `between` range, each a tuple of closed rings with
            the outline first and holes after it, in physical units.
        value_range: Smallest and largest value found in the section, or None if
            there is none.
    """

    isopleth: Isopleth
    levels: tuple[float, ...]
    lines: tuple[ContourLine, ...]
    bands: tuple[tuple[_Points, ...], ...]
    value_range: tuple[float, float] | None
