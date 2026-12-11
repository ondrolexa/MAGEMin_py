"""The builder on analytic models, where the true boundaries are known."""

import math

import pytest

pytest.importorskip("scipy")
shapely = pytest.importorskip("shapely")

from magemin._section.boundary import Indicator, solve_crossing  # noqa: E402
from magemin._section.build import build_section  # noqa: E402
from magemin._section.evaluate import Evaluator, Sample  # noqa: E402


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


def assemblages(section):
    return sorted(f.assemblage for f in section.fields)


def test_crossing_is_solved_to_tolerance():
    ev = Evaluator(two_lines)
    point = solve_crossing(ev, (0.1, 0.2), (0.9, 0.2), Indicator("x")).point
    assert abs(point[0] - (0.5 + 0.1 * math.sin(0.6))) < 1e-4


def test_crossing_lines_give_four_fields_and_one_node():
    section = build_section(two_lines, resolution=12)
    assert assemblages(section) == [("q",), ("q", "x"), ("q", "x", "y"), ("q", "y")]
    assert abs(sum(f.polygon.area for f in section.fields) - 1) < 1e-6
    assert section.report["fields_disagreeing_with_recheck"] == 0
    assert section.report["pairs_breaking_one_phase_rule"] == 0
    ends = [p for b in section.boundaries for p in (b.points[0], b.points[-1])]
    inner = {p for p in ends if 0 < p[0] < 1 and 0 < p[1] < 1}
    assert len(inner) == 1


def test_boundary_vertices_lie_on_the_true_curve():
    section = build_section(two_lines, resolution=12)
    (field,) = [f for f in section.fields if f.assemblage == ("q",)]
    interior = [
        (u, v) for u, v in field.polygon.exterior.coords if 0 < u < 1 and 0 < v < 0.35 and u > 0.3
    ]
    assert interior
    assert max(abs(u - 0.5 - 0.1 * math.sin(3 * v)) for u, v in interior) < 1e-3


def test_replacement_gives_one_line():
    def swap(u, v):
        return {"q": 1.0, "ky" if u + v < 1 else "sill": 0.1}

    section = build_section(swap, resolution=10)
    assert assemblages(section) == [("ky", "q"), ("q", "sill")]
    (ky,) = [f for f in section.fields if "ky" in f.assemblage]
    assert abs(ky.polygon.area - 0.5) < 1e-3


def band(width):
    """Two parallel phase boundaries `width` apart."""

    def model(u, v):
        d = u - 0.4 - 0.3 * v
        modes = {"q": 1.0}
        if d > 0:
            modes["x"] = d
        if d > width:
            modes["y"] = d - width
        return modes

    return model


def test_field_thinner_than_the_lattice_is_kept():
    section = build_section(band(0.006), resolution=16)
    assert assemblages(section) == [("q",), ("q", "x"), ("q", "x", "y")]
    (thin,) = [f for f in section.fields if f.assemblage == ("q", "x")]
    assert abs(thin.polygon.area - 0.006) < 6e-4


def test_field_thinner_than_width_collapses_to_one_line():
    section = build_section(band(4e-4), resolution=16)
    assert assemblages(section) == [("q",), ("q", "x", "y")]
    assert len(section.boundaries) == 1
    assert abs(sum(f.polygon.area for f in section.fields) - 1) < 1e-6


def test_single_point_dropout_leaves_no_island():
    def dropout(u, v):
        modes = two_lines(u, v)
        if math.hypot(u - 0.75, v - 0.25) < 2e-4:
            modes.pop("x", None)
        return modes

    section = build_section(dropout, resolution=12)
    assert len(section.fields) == 4


def test_name_change_is_a_dashed_line_and_no_violation():
    def renamed(u, v):
        return Sample({"q": 1.0, "ilm": 0.1}, frozenset({"q", "ilm" if u < 0.5 else "hem"}))

    section = build_section(renamed, resolution=10)
    assert assemblages(section) == [("hem", "q"), ("ilm", "q")]
    assert all(b.name_only for b in section.boundaries)
    assert section.report["pairs_breaking_one_phase_rule"] == 0


def test_failed_points_do_not_leave_holes():
    def flaky(u, v):
        return None if 0.2 < u < 0.23 and 0.2 < v < 0.23 else two_lines(u, v)

    section = build_section(flaky, resolution=20)
    assert abs(sum(f.polygon.area for f in section.fields) - 1) < 1e-6


def test_band_missed_by_the_lattice_is_found_from_a_crossing_curve():
    def model(u, v):
        modes = {"q": 1.0}
        # "w" is absent in a band narrower than the lattice, where "x" appears.
        if not 0.52 < u < 0.535:
            modes["w"] = abs(u - 0.5275) - 0.0075
        if u > 0.52:
            modes["x"] = u - 0.52
        return modes

    section = build_section(model, resolution=16)
    assert assemblages(section) == [("q", "w"), ("q", "w", "x"), ("q", "x")]


def curve_error(section):
    (field,) = [f for f in section.fields if f.assemblage == ("q",)]
    # Distance of the drawn left boundary from the true curve, along its segments.
    return max(
        abs(u - 0.5 - 0.1 * math.sin(3 * v))
        for u, v in shapely.segmentize(field.polygon.exterior, 1e-3).coords
        if 0.3 < u < 0.7 and 0.02 < v < 0.35
    )


def test_presets_trade_work_for_accuracy():
    draft = build_section(two_lines, quality="draft")
    fine = build_section(two_lines, quality="publication")
    assert assemblages(draft) == assemblages(fine)
    assert draft.report["evaluations"] < fine.report["evaluations"] / 3
    assert curve_error(fine) < curve_error(draft)
    assert (draft.report["quality"], fine.report["quality"]) == ("draft", "publication")


def test_keyword_overrides_the_preset():
    coarse = build_section(two_lines, quality="draft", resolution=8)
    assert (
        coarse.report["lattice_points"]
        < build_section(two_lines, quality="draft").report["lattice_points"]
    )


def test_unknown_quality_is_refused():
    with pytest.raises(ValueError, match="draft, normal, publication"):
        build_section(two_lines, quality="best")
