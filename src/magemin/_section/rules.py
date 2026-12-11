"""Which assemblage changes across one boundary obey the phase rule."""

# Groups of phase abbreviations that are polymorphs of one another (same composition, different
# structure) across the datasets this project wires up (see MAGEMin/README.md's per-dataset
# phase lists): swapping between members of one of these groups is a genuine, clean
# zero-phase-fraction boundary (a polymorph reaction, e.g. `and = sill`) even though it doesn't
# fit the plain "one assemblage is the other plus one phase" pattern -- the phase count doesn't
# change, one polymorph simply replaces another. `"q"`/`"qtz"` are both included since the
# abbreviation differs between the Holland/White/Green-family datasets (`"q"`) and the Stixrude &
# Lithgow-Bertelloni mantle dataset (`"qtz"`).
_POLYMORPH_GROUPS: tuple[frozenset[str], ...] = (
    frozenset({"ky", "sill", "and"}),  # Al2SiO5: kyanite, sillimanite, andalusite
    frozenset({"q", "qtz", "crst", "trd", "coe", "stv"}),  # SiO2: quartz, cristobalite,
    # tridymite, coesite, stishovite
)


def _polymorph_group(phase: str) -> frozenset[str] | None:
    """The polymorph group `phase` belongs to, or `None` if it isn't a recognized polymorph."""
    for group in _POLYMORPH_GROUPS:
        if phase in group:
            return group
    return None


def _is_clean_boundary(assemblage_a: tuple[str, ...], assemblage_b: tuple[str, ...]) -> bool:
    """Whether two adjacent cells' assemblages form a legitimate univariant boundary.

    "Clean" means either one assemblage is exactly the other plus one extra phase (the common
    zero-mode case), or the two assemblages are otherwise identical except for one phase on each
    side that are polymorphs of each other, e.g. `{..., and}` vs. `{..., sill}`. Anything else
    (equal sets, a swap between non-polymorphs, a larger symmetric difference) is not clean.

    Args:
        assemblage_a: One cell's assemblage.
        assemblage_b: The other cell's assemblage.

    Returns:
        Whether the pair is a legitimate boundary.
    """
    set_a, set_b = set(assemblage_a), set(assemblage_b)
    diff_a, diff_b = set_a - set_b, set_b - set_a
    if len(diff_a) == 1 and not diff_b:
        return True
    if len(diff_b) == 1 and not diff_a:
        return True
    if len(diff_a) == 1 and len(diff_b) == 1:
        phase_a, phase_b = next(iter(diff_a)), next(iter(diff_b))
        group = _polymorph_group(phase_a)
        return group is not None and phase_b in group
    return False
