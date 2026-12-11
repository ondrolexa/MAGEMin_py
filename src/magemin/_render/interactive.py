"""Draw a section with Plotly, as a figure or a self-contained interactive page."""

import html
import json
from collections.abc import Sequence
from importlib import resources
from typing import TYPE_CHECKING

import plotly.graph_objects as go

from magemin._render.style import Style

if TYPE_CHECKING:
    from magemin.pseudosection import Contours, Pseudosection

_DASHES = {"-": "solid", "--": "6px,3px", ":": "2px,3px", "-.": "6px,3px,2px,3px"}


def _joined(rings: Sequence) -> tuple[list, list]:
    """Coordinates of several lines as one trace, with gaps between them."""
    xs, ys = [], []
    for ring in rings:
        xs += [*(p[0] for p in ring), None]
        ys += [*(p[1] for p in ring), None]
    return xs, ys


def _add_contours(fig: go.Figure, contours: Sequence[Contours], style: Style) -> None:
    """Add each isopleth as a group of traces with one legend entry."""
    for index, c in enumerate(contours):
        isopleth = c.isopleth
        color = style.isopleth_color(index, isopleth.color)
        line = {
            "color": color,
            "width": 2 * isopleth.linewidth if isopleth.linewidth else 1.6,
            "dash": _DASHES[isopleth.linestyle],
        }
        group = {"legendgroup": f"isopleth{index}", "name": isopleth.title}
        traces = []
        if isopleth.between:
            low, high = (isopleth.fmt.format(v) for v in isopleth.between)
            group["name"] = f"{isopleth.title}: {low} to {high}"
            for rings in c.bands:
                xs, ys = _joined(rings)
                # Hovering inside shows the field; the outline shows the range.
                traces.append(
                    {
                        "x": xs,
                        "y": ys,
                        "mode": "lines",
                        "fill": "toself",
                        "fillcolor": color,
                        "opacity": isopleth.alpha,
                        "line": {"width": 0},
                        "hoverinfo": "skip",
                    }
                )
                traces.append(
                    {
                        "x": xs,
                        "y": ys,
                        "mode": "lines",
                        "line": {**line, "width": 0.8},
                        "hovertemplate": group["name"] + "<extra></extra>",
                    }
                )
        label_x, label_y, label_text = [], [], []
        for level in c.levels:
            pieces = [piece.points for piece in c.lines if piece.level == level]
            if not pieces:
                continue
            xs, ys = _joined(pieces)
            text = isopleth.fmt.format(level)
            traces.append(
                {
                    "x": xs,
                    "y": ys,
                    "mode": "lines",
                    "line": line,
                    "hovertemplate": f"{isopleth.title} = {text}<extra></extra>",
                }
            )
            longest = max(pieces, key=len)
            at = longest[len(longest) // 2]
            label_x.append(at[0])
            label_y.append(at[1])
            label_text.append(text)
        if label_text:
            traces.append(
                {
                    "x": label_x,
                    "y": label_y,
                    "mode": "text",
                    "text": label_text,
                    "textposition": "top center",
                    "textfont": {"size": 11, "color": color},
                    "hoverinfo": "skip",
                }
            )
        for k, trace in enumerate(traces):
            # The legend shows the first trace; one with a line or fill makes a better key.
            fig.add_scatter(**trace, **group, showlegend=k == 0)


def to_plotly(
    section: Pseudosection,
    *,
    style: Style | None = None,
    contours: Sequence[Contours] = (),
) -> go.Figure:
    """Draw `section` as a plotly figure; see `Pseudosection.to_plotly`.

    The first traces are the fields, in the order of `section.fields`, which the
    page's highlighting relies on.
    """
    style = style or Style()
    x, y = section.x_range, section.y_range
    fig = go.Figure()
    label_x, label_y, label_text = [], [], []
    for f, fill in zip(section.fields, style.fills(section.fields), strict=True):
        xs, ys = [], []
        for ring in (f.exterior, *f.holes):
            xs += [*(p[0] for p in ring), None]
            ys += [*(p[1] for p in ring), None]
        text = f"<b>{f.number}</b>  " + " ".join(f.assemblage)
        fig.add_scatter(
            x=xs,
            y=ys,
            mode="lines",
            fill="toself",
            fillcolor=fill,
            line={"width": 0},
            hoveron="fills",
            text=text,
            name=text,
            hoverinfo="text",
        )
        # Fields too narrow for a number show it on hover only.
        if f.label_radius > 0.011:
            label_x.append(f.label_point[0])
            label_y.append(f.label_point[1])
            label_text.append(str(f.number))
    for name_only, dash in ((False, "solid"), (True, "4px,3px")):
        xs, ys = [], []
        for boundary in section.boundaries:
            if boundary.name_only == name_only:
                xs += [*(p[0] for p in boundary.points), None]
                ys += [*(p[1] for p in boundary.points), None]
        fig.add_scatter(
            x=xs,
            y=ys,
            mode="lines",
            line={"color": style.ink, "width": 0.8, "dash": dash},
            hoverinfo="skip",
        )
    fig.add_scatter(
        x=label_x,
        y=label_y,
        mode="text",
        text=label_text,
        textfont={"size": 11, "color": style.ink},
        hoverinfo="skip",
    )
    fig.update_traces(showlegend=False)
    _add_contours(fig, contours, style)
    axis = {"showline": True, "mirror": True, "linecolor": style.ink, "ticks": "outside"}
    fig.update_layout(
        showlegend=bool(contours),
        legend={"orientation": "h", "x": 0, "y": 1.01, "yanchor": "bottom"},
        plot_bgcolor=style.background,
        paper_bgcolor=style.background,
        font={"family": "system-ui, sans-serif", "color": style.ink},
        margin={"l": 60, "r": 10, "t": 30, "b": 50},
        xaxis={"title": section.x_label, "range": list(x), "showgrid": False, **axis},
        yaxis={"title": section.y_label, "range": list(y), "showgrid": False, **axis},
        hoverlabel={"bgcolor": "white"},
    )
    return fig


def to_html(
    section: Pseudosection,
    *,
    title: str | None = None,
    style: Style | None = None,
    contours: Sequence[Contours] = (),
) -> str:
    """Return the interactive page of `section`, which needs no server."""
    style = style or Style()
    plot = to_plotly(section, style=style, contours=contours).to_html(
        full_html=False,
        include_plotlyjs=True,
        div_id="section",
        default_width="100%",
        default_height="100%",
        config={"responsive": True, "scrollZoom": True},
    )
    data = {
        "fields": [
            {"number": f.number, "phases": f.assemblage, "fill": fill}
            for f, fill in zip(section.fields, style.fills(section.fields), strict=True)
        ],
        "highlight": style.highlight,
    }
    page = resources.files("magemin._render").joinpath("page.html").read_text(encoding="utf-8")
    page = page.replace("__TITLE__", html.escape(section.title if title is None else title))
    page = page.replace("__NOTES__", "".join(f"<br>{html.escape(n)}" for n in section.notes()))
    page = page.replace("__BACKGROUND__", style.background).replace("__INK__", style.ink)
    page = page.replace("__HIGHLIGHT__", style.highlight)
    # The plot goes in last, so that nothing in the plotly library is replaced.
    return page.replace("__DATA__", json.dumps(data)).replace("__PLOT__", plot)
