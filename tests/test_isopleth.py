"""`Isopleth` definitions and the contouring of fields, without MAGEMin."""

from types import SimpleNamespace

import pytest
from test_pseudosection import two_lines

from magemin import Isopleth, Pseudosection


@pytest.mark.parametrize(
    "kwargs, message",
    [
        ({"phase": "g", "n": 3, "value": 1.0}, "only one of"),
        ({"phase": "g", "n": 0.5}, "number of contours"),
        ({"phase": "g", "value": []}, "must not be empty"),
        ({"phase": "g", "between": (2, 1)}, "low < high"),
        ({"phase": "g", "linestyle": "dashed"}, "linestyle"),
        ({"phase": "g", "quantity": "modes"}, "unknown phase quantity"),
        ({"phase": "g", "quantity": "em:"}, "unknown phase quantity"),
        ({}, "unknown whole-rock quantity"),
        ({"quantity": "oxides"}, "unknown whole-rock quantity"),
    ],
)
def test_bad_definitions_are_refused(kwargs, message):
    with pytest.raises(ValueError, match=message):
        Isopleth(**kwargs)


def test_definitions_are_normalized_and_named():
    assert Isopleth("g", value=0.1).value == (0.1,)
    assert Isopleth("g", value=[0.2, 0.1]).value == (0.1, 0.2)
    titles = [
        Isopleth("g").title,
        Isopleth("g", "em:gr").title,
        Isopleth("mu", "apfu:Si").title,
        Isopleth("bi", "mg#").title,
        Isopleth(quantity="rho").title,
        Isopleth("g", label="garnet").title,
    ]
    assert titles == ["g mode (mol)", "g gr", "mu Si (apfu)", "bi Mg#", "rho", "garnet"]


@pytest.mark.parametrize(
    "low, high, n, expected",
    [
        (0.0, 1.0, 4, [0.2, 0.4, 0.6, 0.8]),
        (0.013, 0.079, 5, [0.02, 0.03, 0.04, 0.05, 0.06, 0.07]),
        (2324.0, 2659.0, 3, [2400.0, 2500.0, 2600.0]),
        (-1.0, 1.0, 2, [-0.5, 0.5]),  # zero is left out
        (3.0, 3.0, 5, []),
    ],
)
def test_nice_levels(require_section, low, high, n, expected):
    from magemin._section.isopleth import nice_levels

    assert nice_levels(low, high, n) == pytest.approx(expected)


def _contour(polygon, f, spacing=0.1):
    from magemin._section.isopleth import triangulate

    mesh = triangulate(polygon, spacing)
    return [mesh], [[f(*p) for p in mesh.probes]]


def test_concave_field_with_a_hole_is_covered_and_contoured(require_section):
    import shapely

    from magemin._section.isopleth import contour_bands, contour_lines

    # A square with a notch from the top and a hole.
    outline = [(0, 0), (1, 0), (1, 1), (0.6, 1), (0.5, 0.3), (0.4, 1), (0, 1)]
    hole = [(0.1, 0.1), (0.3, 0.1), (0.3, 0.3), (0.1, 0.3)]
    polygon = shapely.Polygon(outline, [hole])
    meshes, values = _contour(polygon, lambda u, v: u + v)

    triangles = [shapely.Polygon([meshes[0].points[i] for i in t]) for t in meshes[0].triangles]
    assert sum(t.area for t in triangles) == pytest.approx(polygon.area)

    lines = contour_lines(meshes, values, 1.2)
    assert lines
    for line in lines:
        assert all(u + v == pytest.approx(1.2, abs=2e-4) for u, v in line)
        assert shapely.LineString(line).difference(polygon.buffer(1e-9)).length == 0

    # The field is split by two parallel lines into three areas that add up to it.
    areas = [
        sum(a.area for a in contour_bands(meshes, values, low, high))
        for low, high in ((-1, 0.8), (0.8, 1.2), (1.2, 3))
    ]
    assert sum(areas) == pytest.approx(polygon.area, rel=1e-3)
    expected = polygon.intersection(shapely.Polygon([(0, 0), (0.8, 0), (0, 0.8)])).area
    assert areas[0] == pytest.approx(expected, rel=1e-3)


def test_missing_values_are_left_out(require_section):
    import shapely

    from magemin._section.isopleth import contour_lines

    square = shapely.box(0, 0, 1, 1)
    meshes, values = _contour(square, lambda u, v: None if u < 0.5 else v)
    (line,) = contour_lines(meshes, values, 0.55)
    assert min(u for u, _ in line) >= 0.5


class _Plane:
    """Four fields, and results that only know where they are."""

    mb_cpx = 0

    def __call__(self, u, v):
        return two_lines(u, v)

    def result(self, u, v):
        return SimpleNamespace(u=u, v=v)

    def close(self):
        pass


@pytest.fixture(scope="module")
def plane(section_available):
    if not section_available:
        pytest.skip("numpy/scipy/shapely not installed")
    return Pseudosection._from_model(_Plane(), x=(0, 100), y=(0, 10), quality="draft")


def test_contours_are_in_physical_units(plane):
    c = plane.contours(Isopleth(quantity=lambda r: r.u + r.v, n=3))
    assert c.levels == (0.5, 1.0, 1.5)
    assert c.value_range == pytest.approx((0, 2), abs=1e-3)
    assert {line.level for line in c.lines} == set(c.levels)
    for line in c.lines:
        for x, y in line.points:
            assert x / 100 + y / 10 == pytest.approx(line.level, abs=2e-4)


def test_range_gives_bands_and_no_lines(plane):
    c = plane.contours(Isopleth(quantity=lambda r: r.u, between=(0.25, 0.75)))
    assert (c.levels, c.lines) == ((), ())
    xs = [x for rings in c.bands for ring in rings for x, _ in ring]
    # Values of the outline are taken 1e-4 of the axis inside the field.
    assert (min(xs), max(xs)) == pytest.approx((25, 75), abs=0.02)


def test_nothing_to_draw_warns(plane):
    with pytest.warns(UserWarning, match="values are"):
        assert plane.contours(Isopleth(quantity=lambda r: r.u, value=2.0)).lines == ()
    with pytest.warns(UserWarning, match="'g' is not stable"):
        assert plane.contours(Isopleth("g")).value_range is None
