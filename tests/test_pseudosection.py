"""The public `Pseudosection`, on analytic models and on small MAGEMin sections.

Nothing here draws, so that it also runs under the sanitizers (see `test_pseudosection_plot.py`).
"""

import math

import pytest

from magemin import Isopleth, Pseudosection, bulk_rocks
from magemin.errors import MAGEMinComputeError

BULK = bulk_rocks.FPWM_PELITE_MP


def two_lines(u, v):
    """X is stable right of a curve, Y above another: four fields around one node."""
    modes = {"q": 1.0}
    x = u - (0.5 + 0.1 * math.sin(3 * v))
    y = v - (0.4 + 0.2 * u)
    if x > 0:
        modes["x"] = x
    if y > 0:
        modes["y"] = y
    return modes


@pytest.fixture(scope="module")
def section(section_available):
    if not section_available:
        pytest.skip("numpy/scipy/shapely not installed")
    return Pseudosection._from_model(two_lines, x=(400, 800), y=(2, 10), quality="draft")


def test_geometry_is_in_physical_units(section):
    assert (section.x_range, section.y_range) == ((400, 800), (2, 10))
    xs = [p[0] for f in section.fields for p in f.exterior]
    ys = [p[1] for f in section.fields for p in f.exterior]
    assert (min(xs), max(xs), min(ys), max(ys)) == (400, 800, 2, 10)
    assert [f.number for f in section.fields] == [1, 2, 3, 4]
    assert section.validate()


def test_queries(section):
    assert section.field_at(x=420, y=2.5).assemblage == ("q",)
    assert section.field_at(x=790, y=9.5).assemblage == ("q", "x", "y")
    assert {f.assemblage for f in section.fields_with("x")} == {("q", "x"), ("q", "x", "y")}
    with pytest.raises(TypeError, match="x=..., y=..."):
        section.field_at(T=500, P=3)
    with pytest.raises(ValueError, match="outside"):
        section.field_at(x=900, y=3)


def test_nothing_computable_is_an_error(require_section):
    with pytest.raises(MAGEMinComputeError, match="no stable assemblage"):
        Pseudosection._from_model(lambda u, v: None, quality="draft")


def test_unknown_quality_is_refused(require_section):
    with pytest.raises(ValueError, match="draft, normal, publication"):
        Pseudosection._from_model(two_lines, quality="best")


@pytest.fixture(scope="module")
def pt(library_available, section_available):
    if not (library_available and section_available):
        pytest.skip("needs libMAGEMin and numpy/scipy/shapely")
    return Pseudosection.pt("mp", (4, 8), (500, 600), BULK, quality="draft")


def test_pt_agrees_with_direct_computation(pt):
    assert (pt.kind, pt.axis_names) == ("PT", ("T", "P"))
    result = pt.compute(T=520, P=5)
    assert result.t == pytest.approx(520 + 273.15)
    assert result.p == pytest.approx(5)
    assert result.solution_phases
    assert pt.field_at(T=520, P=5).assemblage == tuple(sorted(result.ph))


def test_rebuild_with_merge_computes_nothing_it_has(pt):
    computed = len(pt._model.cache)
    merged = pt.rebuild(merge=["ilm"])
    assert merged.merge == ("ilm",) and pt.merge == ()
    assert merged.quality == pt.quality
    assert "ilm" in merged.notes()[0]
    # Only the points where merging changes the curves are new.
    assert len(merged._model.cache) - computed < computed / 2


@pytest.mark.parametrize("kind", ["px", "tx"])
def test_composition_sections(require_library, require_section, kind):
    wet = BULK.values
    dry = tuple(x * 0.2 if name == "H2O" else x for name, x in zip(BULK.oxides, wet, strict=True))
    if kind == "px":
        ps = Pseudosection.px("mp", (4, 8), 600, dry, wet, "mol", quality="draft")
        assert (ps.axis_names, ps.fixed_value) == (("X", "P"), 600)
        point = {"X": 0.5, "P": 6}
    else:
        ps = Pseudosection.tx("mp", 6, (500, 600), dry, wet, "mol", quality="draft")
        assert (ps.axis_names, ps.fixed_value) == (("T", "X"), 6)
        point = {"T": 550, "X": 0.5}
    assert ps.report["covered_area"] == pytest.approx(1, abs=1e-5)
    assert ps.compute(**point).status == 0
    assert ps.fields_with("q")


ISOPLETHS = [
    Isopleth("g", "mode_vol", n=4),
    Isopleth("g", "em:gr", value=0.1),
    Isopleth("fsp", "var:ca", n=3),
    Isopleth("bi", "mg#", n=3),
    Isopleth("mu", "apfu:Si", between=(3.05, 3.15)),
    Isopleth(quantity="rho", n=4),
]


@pytest.mark.parametrize("isopleth", ISOPLETHS, ids=lambda i: i.title)
def test_isopleths_agree_with_direct_computation(pt, isopleth):
    from magemin._section.quantity import value

    contours = pt.contours(isopleth)
    assert contours.lines or contours.bands
    by_name = isopleth.phase in {name for f in pt.fields for name in f.assemblage}
    errors = []
    for line in contours.lines:
        x, y = line.points[len(line.points) // 2]
        found = value(isopleth, pt.compute(T=x, P=y), by_name=by_name)
        if found is not None:
            errors.append(abs(found - line.level) / (contours.value_range[1] - line.level + 1e-12))
    assert not contours.lines or sorted(errors)[len(errors) // 2] < 0.05


def test_isopleths_keep_to_the_fields_with_the_phase(pt):
    import shapely

    contours = pt.contours(Isopleth("g"))
    garnet = shapely.union_all(
        [shapely.Polygon(f.exterior, f.holes) for f in pt.fields_with("g")]
    ).buffer(1e-6)
    assert contours.lines
    assert all(garnet.covers(shapely.LineString(line.points)) for line in contours.lines)
    # Evaluated once: another isopleth computes nothing new.
    computed = len(pt._model.results)
    pt.contours(Isopleth("g", "mode_wt"))
    assert len(pt._model.results) == computed


def test_unknown_end_member_lists_the_available_ones(pt):
    with pytest.raises(ValueError, match="'g' has no 'grs', available: py, alm"):
        pt.contours(Isopleth("g", "em:grs"))
    with pytest.raises(ValueError, match="pure phase"):
        pt.contours(Isopleth("q", "em:gr"))


def test_isopleths_are_reused_on_another_section(require_library, require_section):
    wet = BULK.values
    dry = tuple(x * 0.2 if name == "H2O" else x for name, x in zip(BULK.oxides, wet, strict=True))
    ps = Pseudosection.tx("mp", 6, (500, 600), dry, wet, "mol", quality="draft")
    for isopleth in ISOPLETHS[:2]:
        contours = ps.contours(isopleth)
        assert all(0 <= x <= 1 for line in contours.lines for _, x in line.points)
        assert contours.value_range
