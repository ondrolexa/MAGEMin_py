"""Draw a section as a figure: numbered fields and an assemblage legend."""

from collections.abc import Sequence
from typing import TYPE_CHECKING, Literal

import matplotlib.pyplot as plt
import numpy as np
import shapely
from matplotlib import rc_context
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import PathPatch, Rectangle
from matplotlib.path import Path as MplPath
from shapely import affinity

from magemin._render.style import Style

if TYPE_CHECKING:
    from magemin.isopleth import ContourLine
    from magemin.pseudosection import Contours, Pseudosection

# Page lengths are millimetres.
_MARGIN = {"left": 14.0, "right": 4.0, "top": 8.0, "bottom": 11.0}
_DIGIT, _LINE = 1.2, 2.1  # size of a digit at a 6 point font
_ROW, _CHAR = 2.6, 1.15  # legend line height and mean character width, likewise


def rc_params(style: Style) -> dict:
    """Matplotlib settings needed both when drawing and when saving."""
    return {"pdf.fonttype": 42, "svg.fonttype": "none", "font.size": style.font_size}


def _place_labels(
    entries: list, lines: list, width: float, height: float, em: float = 1.0
) -> tuple[list, int]:
    """Put each number inside its field, or beside it with a leader line.

    Returns (number, anchor, position) triples, and how many were left out.
    """
    page = shapely.box(0, 0, width, height)
    ink = shapely.STRtree(lines) if lines else None
    taken: list = []
    placed, outside, skipped = [], [], 0
    for number, polygon in entries:
        circle = shapely.maximum_inscribed_circle(polygon, tolerance=0.05)
        anchor = np.array(circle.coords[0])
        half_w, half_h = 0.5 * _DIGIT * em * len(str(number)), 0.5 * _LINE * em
        box = shapely.box(*(anchor - (half_w, half_h)), *(anchor + (half_w, half_h)))
        # The corners of a small box may overhang a boundary slightly.
        if circle.length >= 0.85 * max(half_w, half_h):
            placed.append((number, anchor, anchor))
            taken.append(box)
        else:
            outside.append((number, anchor, half_w, half_h, polygon))
    for number, anchor, half_w, half_h, polygon in outside:
        if polygon.area < 0.3:
            skipped += 1
            continue
        best = None
        for radius in (2.5, 4.0, 6.0, 8.5):
            for angle in np.linspace(0, 2 * np.pi, 16, endpoint=False):
                at = anchor + radius * np.array((np.cos(angle), np.sin(angle)))
                box = shapely.box(*(at - (half_w, half_h)), *(at + (half_w, half_h)))
                if not page.contains(box) or any(box.intersects(t) for t in taken):
                    continue
                crossed = 0.0
                if ink is not None:
                    crossed = sum(box.intersection(lines[i]).length for i in ink.query(box))
                cost = 2 * crossed + radius
                if best is None or cost < best[0]:
                    best = (cost, at, box)
        if best is None:
            skipped += 1
            continue
        placed.append((number, anchor, best[1]))
        taken.append(best[2])
    return placed, skipped


def _path(polygon) -> MplPath:
    rings = [polygon.exterior, *polygon.interiors]
    return MplPath.make_compound_path(
        *(MplPath(np.asarray(ring.coords), closed=True) for ring in rings)
    )


def _contour_labels(
    lines: Sequence[ContourLine], pages: list, fmt: str, taken: list, em: float
) -> list[tuple[str, np.ndarray, float]]:
    """Place one value per level on its longest piece, clear of other labels.

    Returns (text, position, angle) triples; `taken` gains their boxes.
    """
    longest: dict[float, shapely.LineString] = {}
    for line, page in zip(lines, pages, strict=True):
        shape = shapely.LineString(page)
        if line.level not in longest or shape.length > longest[line.level].length:
            longest[line.level] = shape
    placed = []
    for level, shape in longest.items():
        text = fmt.format(level)
        half = 0.5 * _DIGIT * em * len(text)
        if shape.length < 3 * half:
            continue
        for fraction in (0.5, 0.35, 0.65, 0.2, 0.8):
            at = fraction * shape.length
            start = shape.interpolate(max(at - half, 0))
            end = shape.interpolate(min(at + half, shape.length))
            angle = np.degrees(np.arctan2(end.y - start.y, end.x - start.x))
            angle = (angle + 90) % 180 - 90  # upright
            box = affinity.rotate(
                shapely.box(-half, -0.5 * _LINE * em, half, 0.5 * _LINE * em).buffer(0.5),
                angle,
                origin=(0, 0),
            )
            middle = shape.interpolate(at)
            box = affinity.translate(box, middle.x, middle.y)
            if not any(box.intersects(t) for t in taken):
                placed.append((text, np.array(middle.coords[0]), float(angle)))
                taken.append(box)
                break
    return placed


def draw(
    section: Pseudosection,
    *,
    width: float = 170.0,
    height: float = 130.0,
    legend: Literal["below", "right"] = "below",
    title: str | None = None,
    style: Style | None = None,
    contours: Sequence[Contours] = (),
) -> Figure:
    """Draw `section` as a pyplot figure; see `Pseudosection.plot`."""
    if legend not in ("below", "right"):
        raise ValueError(f"unknown legend position {legend!r}, use 'below' or 'right'")
    style = style or Style()
    x, y = section.x_range, section.y_range
    origin = np.array((x[0], y[0]))
    # Millimetres on the page per physical unit.
    scale = np.array((width / (x[1] - x[0]), height / (y[1] - y[0])))
    # The font may differ from the 6 points the text sizes are given for.
    em = style.font_size / 6.0

    def to_page(points) -> np.ndarray:
        return (np.asarray(points) - origin) * scale

    def to_data(points) -> np.ndarray:
        return np.asarray(points) / scale + origin

    fields = section.fields
    pages = [
        (f.number, shapely.Polygon(to_page(f.exterior), [to_page(h) for h in f.holes]))
        for f in fields
    ]
    lines = [shapely.LineString(to_page(b.points)) for b in section.boundaries]
    placed, _ = _place_labels(pages, lines, width, height, em)
    # Only assemblages that carry a number somewhere on the plot are listed.
    shown = {number for number, _, _ in placed}
    assemblages = {f.number: f.assemblage for f in fields if f.number in shown}
    # Phases present everywhere are stated once instead of in every entry.
    common = set.intersection(*(set(a) for a in assemblages.values())) if assemblages else set()
    texts = [
        f"{n}. " + " ".join(p for p in assemblages[n] if p not in common)
        for n in sorted(assemblages)
    ]
    notes = section.notes()
    if common:
        notes.insert(0, f"All fields also contain: {' '.join(sorted(common))}.")
    if unlisted := len({f.number for f in fields} - shown):
        plural = "assemblage is" if unlisted == 1 else "assemblages are"
        notes.append(f"{unlisted} {plural} too small to label and not listed.")
    column = max((len(t) for t in texts), default=0) * _CHAR * em + 4
    # A line for each isopleth, after the notes.
    keys = []
    for index, c in enumerate(contours):
        text = c.isopleth.title
        if c.isopleth.between:
            low, high = (c.isopleth.fmt.format(v) for v in c.isopleth.between)
            text = f"{text}: {low} to {high}"
        keys.append((text, style.isopleth_color(index, c.isopleth.color), c.isopleth))
    extra = len(notes) + len(keys)
    row = _ROW * em

    plot_w = _MARGIN["left"] + width + _MARGIN["right"]
    plot_h = _MARGIN["top"] + height + _MARGIN["bottom"]
    if legend == "below":
        columns = max(1, int((plot_w - 4) // column))
        rows = max(1, -(-len(texts) // columns))
        page_w = max(plot_w, column + 4)
        page_h = plot_h + (rows + 1 + extra) * row
        legend_x, legend_top = 4.0, page_h - plot_h
    else:
        rows = max(1, int(height // row) - 1 - extra)
        columns = -(-len(texts) // rows)
        page_w, page_h = plot_w + columns * column + 4, plot_h
        legend_x, legend_top = plot_w + 2, page_h - _MARGIN["top"]

    with rc_context(rc_params(style)):
        figure = plt.figure(figsize=(page_w / 25.4, page_h / 25.4))
        axes = figure.add_axes(
            (
                _MARGIN["left"] / page_w,
                (page_h - _MARGIN["top"] - height) / page_h,
                width / page_w,
                height / page_h,
            )
        )
        axes.set_xlim(*x)
        axes.set_ylim(*y)
        axes.set_xlabel(section.x_label)
        axes.set_ylabel(section.y_label)
        axes.set_title(section.title if title is None else title, fontsize=style.font_size + 2)

        for f, fill in zip(fields, style.fills(fields), strict=True):
            rings = [MplPath(np.asarray(r), closed=True) for r in (f.exterior, *f.holes)]
            path = MplPath.make_compound_path(*rings)
            axes.add_patch(PathPatch(path, facecolor=fill, edgecolor="none"))
        for boundary in section.boundaries:
            axes.plot(
                *np.asarray(boundary.points).T,
                color=style.ink,
                linewidth=style.line_width,
                linestyle=(0, (4, 3)) if boundary.name_only else "-",
                solid_capstyle="round",
            )
        taken = [
            shapely.box(
                *(at - (0.5 * _DIGIT * em * len(str(n)), 0.5 * _LINE * em)),
                *(at + (0.5 * _DIGIT * em * len(str(n)), 0.5 * _LINE * em)),
            )
            for n, _, at in placed
        ]
        for c, (_, color, isopleth) in zip(contours, keys, strict=True):
            for rings in c.bands:
                paths = [MplPath(np.asarray(r), closed=True) for r in rings]
                path = MplPath.make_compound_path(*paths)
                patch = PathPatch(
                    path, facecolor=color, edgecolor="none", alpha=isopleth.alpha, zorder=1.5
                )
                axes.add_patch(patch)
            width_pt = isopleth.linewidth or 1.5 * style.line_width
            for line in c.lines:
                axes.plot(
                    *np.asarray(line.points).T,
                    color=color,
                    linewidth=width_pt,
                    linestyle=isopleth.linestyle,
                    zorder=2.5,
                )
            pages_of = [to_page(line.points) for line in c.lines]
            for label, at, angle in _contour_labels(c.lines, pages_of, isopleth.fmt, taken, em):
                axes.text(
                    *to_data(at),
                    label,
                    ha="center",
                    va="center",
                    rotation=angle,
                    rotation_mode="anchor",
                    color=color,
                    fontsize=style.font_size - 0.5,
                    bbox={"boxstyle": "square,pad=0.05", "facecolor": "white", "edgecolor": "none"},
                    zorder=2.8,
                )
        for number, anchor, at in placed:
            leader = not np.array_equal(anchor, at)
            if leader:
                ends = to_data((anchor, at))
                axes.plot(*ends.T, color=style.ink, linewidth=0.6 * style.line_width)
            box = {"boxstyle": "square,pad=0.05", "facecolor": "white", "edgecolor": "none"}
            axes.text(
                *to_data(at),
                str(number),
                ha="center",
                va="center",
                color=style.ink,
                bbox=box if leader else None,
            )

        def text(left: float, top: float, content: str) -> None:
            figure.text(left / page_w, top / page_h, content, va="top", color=style.ink)

        for i, entry in enumerate(texts):
            text(legend_x + (i // rows) * column, legend_top - (i % rows) * row, entry)
        for i, note in enumerate(notes):
            below = (min(rows, len(texts)) + 0.5 + i) * row
            text(legend_x, legend_top - below, note)
        for i, (label, color, isopleth) in enumerate(keys):
            top = legend_top - (min(rows, len(texts)) + 0.5 + len(notes) + i) * row
            middle = (top - 0.4 * row) / page_h
            if isopleth.between:
                swatch = Rectangle(
                    (legend_x / page_w, middle - 0.3 * row / page_h),
                    5 / page_w,
                    0.6 * row / page_h,
                    facecolor=color,
                    alpha=isopleth.alpha,
                    transform=figure.transFigure,
                )
            else:
                swatch = Line2D(
                    (legend_x / page_w, (legend_x + 5) / page_w),
                    (middle, middle),
                    color=color,
                    linewidth=isopleth.linewidth or 1.5 * style.line_width,
                    linestyle=isopleth.linestyle,
                    transform=figure.transFigure,
                )
            figure.add_artist(swatch)
            text(legend_x + 6.5, top, label)
    return figure
