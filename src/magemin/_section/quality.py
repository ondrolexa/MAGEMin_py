"""How much work goes into building a pseudosection."""

from dataclasses import dataclass


@dataclass(frozen=True)
class Quality:
    """How much work goes into a build. Lengths are fractions of an axis.

    Attributes:
        resolution: Lattice spacing is `1 / resolution`.
        tol: Positional tolerance of a solved boundary point.
        flat: Curves are refined until midpoints move less than this.
        min_segment: Curve segments longer than this are refined; None turns
            refinement off.
        simplify: Tolerance for dropping redundant curve vertices.
        width: Curves closer than this share one path.
    """

    resolution: int
    tol: float
    flat: float
    min_segment: float | None
    simplify: float
    width: float


QUALITY = {
    "draft": Quality(16, 2e-4, 1e-3, None, 2e-4, 2e-3),
    "normal": Quality(48, 2e-5, 3e-4, 0.008, 2e-4, 1e-3),
    # `width` is already about a line width on a printed page, so it stays.
    "publication": Quality(96, 1e-5, 1e-4, 0.004, 1e-4, 1e-3),
}
