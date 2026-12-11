"""The value of an `Isopleth` in one MAGEMin result."""

import math

from magemin._solvus import base_phase_name
from magemin.isopleth import Isopleth
from magemin.results import EquilibriumResult

_FRACTIONS = {"mode": "ph_frac", "mode_wt": "ph_frac_wt", "mode_vol": "ph_frac_vol"}
# Prefix of a quantity -> the phase attributes with its names and values.
_COMPOSITIONS = {
    "em": ("em_names", "em_frac"),
    "sf": ("site_fraction_names", "site_fractions"),
    "var": ("comp_variable_names", "comp_variables"),
}


def _matches(result: EquilibriumResult, phase: str, by_name: bool, mb_cpx: int) -> list[int]:
    """Indices of the stable phases that `phase` stands for."""
    if by_name:
        return [i for i, name in enumerate(result.ph) if name == phase]
    return [
        i
        for i, name in enumerate(result.ph)
        if base_phase_name(result.database, name, mb_cpx) == phase
    ]


def _lookup(names: tuple[str, ...], values: tuple[float, ...], name: str, phase: str) -> float:
    if name not in names:
        raise ValueError(f"{phase!r} has no {name!r}, available: {', '.join(names) or 'none'}")
    return values[names.index(name)]


def _composition(isopleth: Isopleth, result: EquilibriumResult, i: int) -> float | None:
    quantity, name = isopleth.quantity, isopleth.phase
    solution = result.ph_type[i] == 1
    phases = result.solution_phases if solution else result.pure_phases
    phase = phases[result.ph_id[i]]
    if callable(quantity):
        return quantity(phase, result)
    if quantity == "mg#":
        mg, fe = (_lookup(result.elements, phase.comp_apfu, e, name) for e in ("Mg", "Fe"))
        return mg / (mg + fe) if mg + fe > 1e-9 else None
    prefix, _, key = quantity.partition(":")
    if prefix == "apfu":
        return _lookup(result.elements, phase.comp_apfu, key, name)
    if not solution:
        raise ValueError(f"{name!r} is a pure phase, it has no {quantity!r}")
    names, values = _COMPOSITIONS[prefix]
    return _lookup(getattr(phase, names), getattr(phase, values), key, name)


def value(
    isopleth: Isopleth, result: EquilibriumResult, *, by_name: bool = True, mb_cpx: int = 0
) -> float | None:
    """Return the isopleth's quantity in `result`.

    Args:
        isopleth: The definition.
        result: A full (not `light`) result.
        by_name: Match `isopleth.phase` against assigned phase names rather than
            solution models.
        mb_cpx: The `mbCpx` model variant, which `base_phase_name` needs.

    Returns:
        The value, or None if the phase is not stable or the value is undefined.

    Raises:
        ValueError: If the phase has no end-member, site or element of that name.
    """
    quantity = isopleth.quantity
    if isopleth.phase is None:
        out = quantity(result) if callable(quantity) else getattr(result, quantity)
    else:
        found = _matches(result, isopleth.phase, by_name, mb_cpx)
        if not found:
            return None
        if not callable(quantity) and quantity in _FRACTIONS:
            fractions = getattr(result, _FRACTIONS[quantity])
            out = sum(fractions[i] for i in found)
        else:
            out = _composition(isopleth, result, max(found, key=lambda i: result.ph_frac[i]))
    if out is None or not math.isfinite(out):
        return None
    return float(out)
