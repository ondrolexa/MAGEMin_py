"""Figures, interactive pages and `show()` of a `Pseudosection`."""

from pathlib import Path
from urllib.parse import urlparse
from urllib.request import url2pathname

import pytest
from test_isopleth import _Plane
from test_pseudosection import two_lines

from magemin import Isopleth, Pseudosection, Style


@pytest.fixture(scope="module")
def section(plot_available):
    if not plot_available:
        pytest.skip("plot extra not installed")
    return Pseudosection._from_model(two_lines, x=(400, 800), y=(2, 10), quality="draft")


@pytest.mark.parametrize("legend", ["below", "right"])
def test_svg_holds_numbers_and_legend(section, tmp_path, legend):
    out = tmp_path / "s.svg"
    section.save(out, legend=legend)
    svg = out.read_text()
    # "q" is everywhere, so it is stated once and left out of the entries.
    assert "All fields also contain: q." in svg
    assert all(f">{f.number}. " in svg for f in section.fields)


@pytest.mark.parametrize("suffix, magic", [(".pdf", b"%PDF"), (".png", b"\x89PNG")])
def test_other_figure_formats(section, tmp_path, suffix, magic):
    out = tmp_path / f"s{suffix}"
    section.save(out)
    assert out.read_bytes().startswith(magic)


def test_plot_axes_are_physical_and_figures_are_closed(section, tmp_path):
    import matplotlib.pyplot as plt

    figure = section.plot(style=Style(fill=lambda f: "#ff0000"))
    assert figure.axes[0].get_xlim() == (400, 800)
    assert figure.axes[0].get_ylim() == (2, 10)
    plt.close(figure)
    section.save(tmp_path / "s.pdf")
    assert not plt.get_fignums()


def test_html_page(section, tmp_path):
    out = tmp_path / "s.html"
    section.save(out, title="a <title>")
    page = out.read_text(encoding="utf-8")
    assert "a &lt;title&gt;" in page
    assert '"highlight": "#eda100"' in page
    assert not any(token in page[:3000] for token in ("__INK__", "__BACKGROUND__"))
    assert len(section.to_plotly().data) == len(section.fields) + 3


def test_unknown_suffix_is_refused(section, tmp_path):
    with pytest.raises(ValueError, match=".html, .pdf, .svg or .png"):
        section.save(tmp_path / "s.jpg")


def test_show_draws_with_matplotlib_by_default(section, monkeypatch):
    import matplotlib.pyplot as plt

    shown = []
    monkeypatch.setattr(plt, "show", lambda: shown.append(True))
    monkeypatch.setattr("webbrowser.open", lambda url: pytest.fail("opened a browser"))
    section.show()
    assert shown == [True]
    plt.close("all")


def test_show_interactive_opens_the_page(section, monkeypatch):
    opened = []
    monkeypatch.setattr("webbrowser.open", lambda url: opened.append(url) or True)
    section.show(interactive=True)
    page = Path(url2pathname(urlparse(opened[0]).path))
    assert page.suffix == ".html" and 'id="section"' in page.read_text(encoding="utf-8")
    page.unlink()


def test_show_interactive_without_browser_warns(section, monkeypatch):
    monkeypatch.setattr("webbrowser.open", lambda url: False)
    with pytest.warns(UserWarning, match="page is at"):
        section.show(interactive=True)


ISOPLETHS = [
    Isopleth(quantity=lambda r: r.u, value=[0.25, 0.75], label="east"),
    Isopleth(quantity=lambda r: r.v, between=(0.2, 0.4), label="north", color="green"),
]


@pytest.fixture(scope="module")
def plane(plot_available):
    if not plot_available:
        pytest.skip("plot extra not installed")
    return Pseudosection._from_model(_Plane(), x=(400, 800), y=(2, 10), quality="draft")


def test_figure_holds_contours_values_and_keys(plane, tmp_path):
    out = tmp_path / "s.svg"
    plane.save(out, isopleths=ISOPLETHS)
    svg = out.read_text()
    assert all(text in svg for text in (">0.25</text>", ">0.75</text>", ">east</text>"))
    assert ">north: 0.2 to 0.4</text>" in svg
    # A single isopleth needs no list.
    plane.save(out, isopleths=ISOPLETHS[0], legend="right")
    assert ">east</text>" in out.read_text()


def test_interactive_isopleths_can_be_toggled(plane, tmp_path):
    figure = plane.to_plotly(isopleths=ISOPLETHS)
    keys = [t for t in figure.data if t.showlegend]
    assert [t.name for t in keys] == ["east", "north: 0.2 to 0.4"]
    assert figure.layout.showlegend
    assert any(t.hovertemplate == "east = 0.25<extra></extra>" for t in figure.data)
    # The page's highlighting counts on the fields coming first.
    assert all(t.fill == "toself" for t in figure.data[: len(plane.fields)])
    out = tmp_path / "s.html"
    plane.save(out, isopleths=ISOPLETHS)
    assert "north: 0.2 to 0.4" in out.read_text(encoding="utf-8")
