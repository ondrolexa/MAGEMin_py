"""Colours and line weights shared by the static figure and the interactive page."""

from collections.abc import Callable, Sequence
from dataclasses import dataclass
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from magemin.pseudosection import Field


@dataclass(frozen=True)
class Style:
    """How a pseudosection is drawn.

    Attributes:
        ramp: Fill colours from light to dark; fields with more phases are darker.
        ink: Colour of lines and text.
        highlight: Fill of highlighted fields on the interactive page.
        background: Page background of the interactive page.
        line_width: Boundary width in points, in the static figure.
        font_size: Font size in points, in the static figure.
        fill: Returns the fill colour of one field, instead of `ramp`.
        isopleth_colors: Colours of isopleths that have none of their own, in turn.
    """

    ramp: Sequence[str] = (
        "#cde2fb",
        "#b7d3f6",
        "#9ec5f4",
        "#86b6ef",
        "#6da7ec",
        "#5598e7",
        "#3987e5",
    )
    ink: str = "#0b0b0b"
    highlight: str = "#eda100"
    background: str = "#fcfcfb"
    line_width: float = 0.4
    font_size: float = 6.0
    fill: Callable[[Field], str] | None = None
    isopleth_colors: Sequence[str] = (
        "#c1121f",
        "#1b7f3b",
        "#7a2e9d",
        "#b35400",
        "#006d77",
        "#5c4033",
    )

    def fills(self, fields: Sequence[Field]) -> list[str]:
        """Return the fill colour of each field."""
        if self.fill is not None:
            return [self.fill(f) for f in fields]
        levels = sorted({len(f.assemblage) for f in fields})
        top = max(len(levels) - 1, 1)
        last = len(self.ramp) - 1
        return [self.ramp[round(levels.index(len(f.assemblage)) * last / top)] for f in fields]

    def isopleth_color(self, index: int, color: str | None) -> str:
        """Return `color`, or the colour of the `index`-th isopleth if None."""
        return color or self.isopleth_colors[index % len(self.isopleth_colors)]
