"""P-T, P-X and T-X pseudosections with solved boundaries.

Every boundary is the line where the amount of one phase is zero. It is solved
point by point and the stability fields are the polygons these lines enclose.
Building a section needs the optional `plot` extra (`pip install magemin[plot]`);
importing this module does not.
"""

from __future__ import annotations

import importlib
import os
import tempfile
import warnings
import webbrowser
from collections.abc import Mapping, Sequence
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path
from typing import TYPE_CHECKING, Literal

from magemin._render.style import Style
from magemin._section import axes
from magemin._section.model import MageminModel
from magemin._section.quality import QUALITY, Quality
from magemin.bulk_rocks import BulkRock
from magemin.core import _normalize_model_variants
from magemin.errors import MAGEMinPlottingError
from magemin.isopleth import ContourLine, Contours, Isopleth
from magemin.results import EquilibriumResult

if TYPE_CHECKING:
    import matplotlib.figure
    import plotly.graph_objects

__all__ = [
    "Boundary",
    "ContourLine",
    "Contours",
    "Field",
    "Isopleth",
    "Pseudosection",
    "Quality",
    "Style",
]

_Points = tuple[tuple[float, float], ...]
_FIGURE_SUFFIXES = (".pdf", ".svg", ".png")


def _require(*modules: str) -> None:
    """Raise a helpful error if an optional dependency is missing."""
    try:
        for module in modules:
            importlib.import_module(module)
    except ImportError as exc:
        raise MAGEMinPlottingError(
            f"{exc.name} is required for pseudosections; run `pip install magemin[plot]`"
        ) from exc


@dataclass(frozen=True, slots=True)
class Field:
    """One stability field of a `Pseudosection`.

    All coordinates are `(horizontal, vertical)` pairs in physical units.

    Attributes:
        number: Number of the assemblage, as shown on plots; the largest field
            has number 1, and fields with the same assemblage share a number.
        assemblage: Stable phase names, sorted; empty if it could not be determined.
        models: The same phases by solution model; a second phase of one model
            is `model#2`.
        exterior: Outline, as a closed ring.
        holes: Outlines of the fields enclosed in this one.
        label_point: The point farthest from the outline.
        label_radius: Its distance from the outline, as a fraction of the axes.
    """

    number: int
    assemblage: tuple[str, ...]
    models: tuple[str, ...]
    exterior: _Points
    holes: tuple[_Points, ...]
    label_point: tuple[float, float]
    label_radius: float


@dataclass(frozen=True, slots=True)
class Boundary:
    """The line shared by two fields.

    Attributes:
        points: The polyline, as `(horizontal, vertical)` pairs in physical units.
        name_only: Only a phase name changes; no phase appears or disappears.
    """

    points: _Points
    name_only: bool


@dataclass(frozen=True, slots=True)
class Pseudosection:
    """A P-T, P-X or T-X pseudosection.

    Construct with `Pseudosection.pt`, `.px` or `.tx`. Temperature is always
    horizontal and pressure vertical when they are present, so the axes are
    (T, P) for a P-T, (X, P) for a P-X and (T, X) for a T-X section.

    Attributes:
        kind: `"PT"`, `"PX"` or `"TX"`.
        database: The database acronym the section was computed with.
        axis_names: Short names of the horizontal and vertical axes.
        x_label: Title of the horizontal axis.
        y_label: Title of the vertical axis.
        x_range: Physical `(min, max)` of the horizontal axis.
        y_range: Physical `(min, max)` of the vertical axis.
        fixed_label: Description of the held-fixed parameter of a P-X or T-X
            section, e.g. `"T = 900 °C"`; None for P-T.
        fixed_value: Its value (T for P-X, P for T-X); None for P-T.
        fields: The stability fields, ordered by number.
        boundaries: The lines between them.
        quality: The settings the section was built with.
        merge: Solution models shown as one phase.
        report: Quality and cost figures of the build. Watch
            `of_which_unexplained` (rule breaks the model does not account
            for), `failed_points`, `short_arcs` and `sharp_turns`.
    """

    kind: Literal["PT", "PX", "TX", "custom"]
    database: str
    axis_names: tuple[str, str]
    x_label: str
    y_label: str
    x_range: tuple[float, float]
    y_range: tuple[float, float]
    fixed_label: str | None
    fixed_value: float | None
    fields: tuple[Field, ...]
    boundaries: tuple[Boundary, ...]
    quality: Quality
    merge: tuple[str, ...]
    report: dict = field(hash=False)
    # The model with its cache, for `compute()` and `rebuild()`.
    _model: object = field(repr=False, compare=False)

    @classmethod
    def pt(
        cls,
        database: str,
        P: tuple[float, float],
        T: tuple[float, float],
        bulk: Sequence[float] | BulkRock,
        sys_in: Literal["mol", "wt"] | None = None,
        *,
        quality: str | Quality = "normal",
        merge: Sequence[str] = (),
        buffer: str | None = None,
        buffer_value: float | None = None,
        suppress_phases: Sequence[str] | None = None,
        solver: int = 2,
        optimizer: int = 0,
        final_newton_step: bool = True,
        model_variants: int | Mapping[str, int] | None = None,
        max_workers: int | None = None,
        verbose: bool = False,
        check_solvus: bool = False,
    ) -> Pseudosection:
        """Compute a pressure-temperature pseudosection.

        Args:
            database: Database acronym, as for `MAGEMin(database)`.
            P: Pressure range `(min, max)` in kbar.
            T: Temperature range `(min, max)` in Celsius.
            bulk: Bulk composition, as for `MAGEMin.compute`.
            sys_in: Composition unit, as for `MAGEMin.compute`.
            quality: `"draft"` for a quick first view, `"normal"`, `"publication"`
                for finer geometry, or a `Quality`.
            merge: Solution models to show as one phase however many
                compositions of them coexist, e.g. `["ilm"]`. The section is then
                no longer a strict phase-rule diagram, and plots say so.
            buffer: As for `MAGEMin.compute`.
            buffer_value: As for `MAGEMin.compute`.
            suppress_phases: As for `MAGEMin.compute`.
            solver: As for `MAGEMin.__init__`.
            optimizer: As for `MAGEMin.__init__`.
            final_newton_step: As for `MAGEMin.__init__`.
            model_variants: As for `MAGEMin.__init__`.
            max_workers: Threads; defaults to `min(8, os.cpu_count())`, as more
                than about 8 is slower.
            verbose: As for `MAGEMin.__init__`.
            check_solvus: Look for coexisting compositions of one solution model
                (muscovite and paragonite, two feldspars, ...) that MAGEMin
                missed, which show as ragged boundaries or false fields. At every
                point with one composition of such a model, its driving force is
                searched; where positive, the other composition counts as stable.
                Off by default, as it can double the time of a build.
                `report["solvus_corrections"]` counts the points corrected;
                `compute()` and isopleths still show what MAGEMin returns there.
                tc databases only.

        Returns:
            The computed pseudosection.

        Raises:
            MAGEMinPlottingError: If the `plot` extra is not installed.
            MAGEMinComputeError: If no point of the section can be computed.
            ValueError: If `quality` is not a known preset, or `check_solvus` is
                asked for an `sb` database.
        """
        mapping = axes.pt_mapping(
            P,
            T,
            bulk,
            sys_in,
            buffer=buffer,
            buffer_value=buffer_value,
            suppress_phases=suppress_phases,
        )
        options = _handle_options(solver, optimizer, final_newton_step, model_variants, verbose)
        model = MageminModel(
            database, mapping, merge=merge, options=options, check_solvus=check_solvus
        )
        return cls._build(model, quality, max_workers)

    @classmethod
    def px(
        cls,
        database: str,
        P: tuple[float, float],
        T: float,
        bulk_a: Sequence[float] | BulkRock,
        bulk_b: Sequence[float] | BulkRock,
        sys_in: Literal["mol", "wt"] | None = None,
        *,
        quality: str | Quality = "normal",
        merge: Sequence[str] = (),
        buffer: str | None = None,
        buffer_value: float | None = None,
        suppress_phases: Sequence[str] | None = None,
        solver: int = 2,
        optimizer: int = 0,
        final_newton_step: bool = True,
        model_variants: int | Mapping[str, int] | None = None,
        max_workers: int | None = None,
        verbose: bool = False,
        check_solvus: bool = False,
    ) -> Pseudosection:
        """Compute a pressure-composition pseudosection at fixed temperature.

        `X` runs from 0 (`bulk_a`) to 1 (`bulk_b`), interpolated per oxide.

        Args:
            database: Database acronym, as for `MAGEMin(database)`.
            P: Pressure range `(min, max)` in kbar.
            T: Fixed temperature in Celsius.
            bulk_a: Bulk composition at `X=0`.
            bulk_b: Bulk composition at `X=1`, with the same oxide order.
            sys_in: Composition unit. Required unless `bulk_a`/`bulk_b` are both
                `BulkRock` instances with a matching `sys_in`.
            quality: As for `Pseudosection.pt`.
            merge: As for `Pseudosection.pt`.
            buffer: As for `MAGEMin.compute`.
            buffer_value: As for `MAGEMin.compute`.
            suppress_phases: As for `MAGEMin.compute`.
            solver: As for `MAGEMin.__init__`.
            optimizer: As for `MAGEMin.__init__`.
            final_newton_step: As for `MAGEMin.__init__`.
            model_variants: As for `MAGEMin.__init__`.
            max_workers: As for `Pseudosection.pt`.
            verbose: As for `MAGEMin.__init__`.
            check_solvus: As for `Pseudosection.pt`.

        Returns:
            The computed pseudosection.
        """
        mapping = axes.px_mapping(
            P,
            T,
            bulk_a,
            bulk_b,
            sys_in,
            buffer=buffer,
            buffer_value=buffer_value,
            suppress_phases=suppress_phases,
        )
        options = _handle_options(solver, optimizer, final_newton_step, model_variants, verbose)
        model = MageminModel(
            database, mapping, merge=merge, options=options, check_solvus=check_solvus
        )
        return cls._build(model, quality, max_workers)

    @classmethod
    def tx(
        cls,
        database: str,
        P: float,
        T: tuple[float, float],
        bulk_a: Sequence[float] | BulkRock,
        bulk_b: Sequence[float] | BulkRock,
        sys_in: Literal["mol", "wt"] | None = None,
        *,
        quality: str | Quality = "normal",
        merge: Sequence[str] = (),
        buffer: str | None = None,
        buffer_value: float | None = None,
        suppress_phases: Sequence[str] | None = None,
        solver: int = 2,
        optimizer: int = 0,
        final_newton_step: bool = True,
        model_variants: int | Mapping[str, int] | None = None,
        max_workers: int | None = None,
        verbose: bool = False,
        check_solvus: bool = False,
    ) -> Pseudosection:
        """Compute a temperature-composition pseudosection at fixed pressure.

        `X` runs from 0 (`bulk_a`) to 1 (`bulk_b`), interpolated per oxide.

        Args:
            database: Database acronym, as for `MAGEMin(database)`.
            P: Fixed pressure in kbar.
            T: Temperature range `(min, max)` in Celsius.
            bulk_a: Bulk composition at `X=0`.
            bulk_b: Bulk composition at `X=1`, with the same oxide order.
            sys_in: Composition unit. Required unless `bulk_a`/`bulk_b` are both
                `BulkRock` instances with a matching `sys_in`.
            quality: As for `Pseudosection.pt`.
            merge: As for `Pseudosection.pt`.
            buffer: As for `MAGEMin.compute`.
            buffer_value: As for `MAGEMin.compute`.
            suppress_phases: As for `MAGEMin.compute`.
            solver: As for `MAGEMin.__init__`.
            optimizer: As for `MAGEMin.__init__`.
            final_newton_step: As for `MAGEMin.__init__`.
            model_variants: As for `MAGEMin.__init__`.
            max_workers: As for `Pseudosection.pt`.
            verbose: As for `MAGEMin.__init__`.
            check_solvus: As for `Pseudosection.pt`.

        Returns:
            The computed pseudosection.
        """
        mapping = axes.tx_mapping(
            P,
            T,
            bulk_a,
            bulk_b,
            sys_in,
            buffer=buffer,
            buffer_value=buffer_value,
            suppress_phases=suppress_phases,
        )
        options = _handle_options(solver, optimizer, final_newton_step, model_variants, verbose)
        model = MageminModel(
            database, mapping, merge=merge, options=options, check_solvus=check_solvus
        )
        return cls._build(model, quality, max_workers)

    @classmethod
    def _from_model(
        cls,
        model: object,
        *,
        x: tuple[float, float] = (0.0, 1.0),
        y: tuple[float, float] = (0.0, 1.0),
        quality: str | Quality = "normal",
        max_workers: int | None = None,
    ) -> Pseudosection:
        """Build a section of any `(u, v) -> {phase: mode}` function, for tests."""
        mapping = axes.AxisMapping("custom", ("x", "y"), ("x", "y"), (x, y), None, None)
        return cls._build(model, quality, max_workers, mapping=mapping)

    @classmethod
    def _build(
        cls,
        model: object,
        quality: str | Quality,
        max_workers: int | None,
        *,
        mapping: axes.AxisMapping | None = None,
    ) -> Pseudosection:
        """Run the builder and convert its result to physical units."""
        _require("numpy", "scipy", "shapely")
        import shapely

        from magemin._section.build import build_section, numbered

        if isinstance(quality, str) and quality not in QUALITY:
            raise ValueError(f"unknown quality {quality!r}, use one of {', '.join(QUALITY)}")
        settings = QUALITY[quality] if isinstance(quality, str) else quality
        mapping = mapping or model.mapping
        try:
            section = build_section(
                model, quality=settings, max_workers=max_workers or min(8, os.cpu_count() or 1)
            )
        finally:
            if isinstance(model, MageminModel):
                model.close()
        section.report["quality"] = quality if isinstance(quality, str) else "custom"
        if getattr(model, "check_solvus", False):
            section.report["solvus_corrections"] = len(model.missed)
        (x0, x1), (y0, y1) = mapping.ranges

        def physical(points: Sequence) -> _Points:
            return tuple((x0 + u * (x1 - x0), y0 + v * (y1 - y0)) for u, v in points)

        fields = []
        for number, f in numbered(section):
            circle = shapely.maximum_inscribed_circle(f.polygon, tolerance=1e-4)
            fields.append(
                Field(
                    number,
                    f.assemblage,
                    f.models,
                    physical(f.polygon.exterior.coords),
                    tuple(physical(ring.coords) for ring in f.polygon.interiors),
                    physical([circle.coords[0]])[0],
                    circle.length,
                )
            )
        fixed = mapping.fixed
        return cls(
            kind=mapping.kind,
            database=getattr(model, "database", ""),
            axis_names=mapping.names,
            x_label=mapping.labels[0],
            y_label=mapping.labels[1],
            x_range=mapping.ranges[0],
            y_range=mapping.ranges[1],
            fixed_label=fixed[2] if fixed else None,
            fixed_value=fixed[1] if fixed else None,
            fields=tuple(sorted(fields, key=lambda f: f.number)),
            boundaries=tuple(Boundary(physical(b.points), b.name_only) for b in section.boundaries),
            quality=settings,
            merge=getattr(model, "merge", ()),
            report=section.report,
            _model=model,
        )

    def __str__(self) -> str:
        """Return a human-readable summary."""
        lines = [self.title]
        for label, limits in ((self.x_label, self.x_range), (self.y_label, self.y_range)):
            lines.append(f"  {label:<21}: {limits[0]:g} - {limits[1]:g}")
        lines.append(f"  Fields               : {len(self.fields)}")
        lines.append(f"  Distinct assemblages : {len({f.assemblage for f in self.fields})}")
        lines.append(f"  Points computed      : {self.report['evaluations']}")
        lines.append(f"  Unexplained breaks   : {self.report['of_which_unexplained']}")
        return "\n".join(lines)

    @property
    def title(self) -> str:
        """Default title of plots."""
        name = {"PT": "P-T", "PX": "P-X", "TX": "T-X"}.get(self.kind, self.kind)
        title = f"{name} pseudosection ({self.database})"
        return f"{title}, {self.fixed_label}" if self.fixed_label else title

    @property
    def options(self) -> dict[str, object]:
        """The `MAGEMin` options the section was computed with (`solver`, ...)."""
        return dict(self._model.options)

    def notes(self) -> list[str]:
        """Sentences a caption of this section needs."""
        notes = []
        if self.merge:
            names = ", ".join(self.merge)
            notes.append(f"All compositions of the {names} model count as one phase.")
        if any(b.name_only for b in self.boundaries):
            notes.append("Dashed line: only a phase name changes.")
        return notes

    def fields_with(self, *phases: str) -> list[Field]:
        """Return the fields whose assemblage contains all of `phases`."""
        return [f for f in self.fields if set(phases) <= set(f.assemblage)]

    def _uv(self, coords: Mapping[str, float]) -> tuple[float, float]:
        """Convert physical coordinates, given by axis name, to the unit square."""
        if set(coords) != set(self.axis_names):
            x, y = self.axis_names
            raise TypeError(f"give the point as {x}=..., {y}=...")
        out = []
        for name, (low, high) in zip(self.axis_names, (self.x_range, self.y_range), strict=True):
            value = coords[name]
            if not low <= value <= high:
                raise ValueError(f"{name}={value:g} is outside {low:g} - {high:g}")
            out.append((value - low) / (high - low))
        return out[0], out[1]

    def field_at(self, **coords: float) -> Field:
        """Return the field at a point, e.g. `field_at(T=600, P=6)` of a P-T section.

        Args:
            **coords: The two coordinates, named as in `axis_names`.

        Returns:
            The field containing the point.

        Raises:
            TypeError: If the names are not those of the section's axes.
            ValueError: If the point is outside the section.
        """
        self._uv(coords)
        _require("shapely")
        import shapely

        point = shapely.Point(*(coords[name] for name in self.axis_names))
        polygons = [shapely.Polygon(f.exterior, f.holes) for f in self.fields]
        # Nearest rather than containing, so that points on a boundary count too.
        return min(zip(self.fields, polygons, strict=True), key=lambda p: p[1].distance(point))[0]

    def compute(self, **coords: float) -> EquilibriumResult:
        """Minimize at a point of the section, e.g. `compute(T=600, P=6)`.

        Uses the section's bulk composition, database and options, and returns
        the full result (phase compositions, densities, velocities, ...).

        Args:
            **coords: The two coordinates, named as in `axis_names`.

        Returns:
            The equilibrium at that point.

        Raises:
            TypeError: If the names are not those of the section's axes.
            ValueError: If the point is outside the section.
        """
        u, v = self._uv(coords)
        try:
            return self._model.compute(u, v)
        finally:
            self._model.close()

    def rebuild(
        self,
        *,
        quality: str | Quality | None = None,
        merge: Sequence[str] | None = None,
        max_workers: int | None = None,
        check_solvus: bool | None = None,
    ) -> Pseudosection:
        """Build the section again with another quality, `merge` or `check_solvus`.

        Points already computed are reused, unless `check_solvus` changes. This
        instance is left unchanged.

        Args:
            quality: As for `Pseudosection.pt`; None keeps the current one.
            merge: As for `Pseudosection.pt`; None keeps the current one.
            max_workers: As for `Pseudosection.pt`.
            check_solvus: As for `Pseudosection.pt`; None keeps the current one.

        Returns:
            The new pseudosection.
        """
        old = self._model
        if check_solvus is None:
            check_solvus = old.check_solvus
        same = check_solvus == old.check_solvus
        model = MageminModel(
            self.database,
            old.mapping,
            merge=self.merge if merge is None else merge,
            options=old.options,
            cache=old.cache if same else None,
            results=old.results,
            check_solvus=check_solvus,
            missed=old.missed if same else None,
        )
        if quality is None:
            quality = self.report["quality"]
            if quality == "custom":
                quality = self.quality
        return self._build(model, quality, max_workers)

    def validate(self) -> bool:
        """Check the finished section against the model and the phase rule.

        Returns:
            True if every pair of neighbouring fields differs by one phase (or a
            polymorph) or the model accounts for the jump, every field has an
            assemblage and agrees with a recheck. See `report` for details.
        """
        keys = ("of_which_unexplained", "unresolved_fields", "fields_disagreeing_with_recheck")
        return not any(self.report[key] for key in keys)

    def contours(self, isopleth: Isopleth, *, max_workers: int | None = None) -> Contours:
        """Evaluate an isopleth on this section.

        Every field is contoured on its own, from values on a grid of
        `quality.resolution` (at least 32) and along the field's outline. The
        first call computes these points, which takes seconds; they are kept, so
        further isopleths of this section cost almost nothing.

        Args:
            isopleth: What to contour.
            max_workers: As for `Pseudosection.pt`.

        Returns:
            Its contour lines or bands, in physical units.

        Raises:
            MAGEMinPlottingError: If the `plot` extra is not installed.
            ValueError: If the phase has no end-member, site or element of that name.

        Warns:
            UserWarning: If there is nothing to draw.
        """
        _require("shapely")
        import shapely

        from magemin._section.isopleth import (
            contour_bands,
            contour_lines,
            nice_levels,
            triangulate,
        )
        from magemin._section.quantity import value

        phase = isopleth.phase
        names = {name for f in self.fields for name in f.assemblage}
        # A merged model stands for all its names.
        by_name = phase in names and phase not in self.merge
        fields = [
            f
            for f in self.fields
            if phase is None
            or phase in f.assemblage
            or (not by_name and phase in {m.partition("#")[0] for m in f.models})
        ]
        (x0, x1), (y0, y1) = self.x_range, self.y_range

        def unit(points: _Points) -> list[tuple[float, float]]:
            return [((x - x0) / (x1 - x0), (y - y0) / (y1 - y0)) for x, y in points]

        def physical(points: Sequence) -> _Points:
            return tuple((x0 + u * (x1 - x0), y0 + v * (y1 - y0)) for u, v in points)

        spacing = 1 / max(self.quality.resolution, 32)
        meshes = [
            triangulate(shapely.Polygon(unit(f.exterior), [unit(h) for h in f.holes]), spacing)
            for f in fields
        ]
        probes = list(dict.fromkeys(p for mesh in meshes for p in mesh.probes))
        model = self._model
        try:
            with ThreadPoolExecutor(max_workers or min(8, os.cpu_count() or 1)) as pool:
                results = list(pool.map(lambda p: model.result(*p), probes))
        finally:
            model.close()
        found = {
            p: None
            if result is None
            else value(isopleth, result, by_name=by_name, mb_cpx=model.mb_cpx)
            for p, result in zip(probes, results, strict=True)
        }
        values = [[found[p] for p in mesh.probes] for mesh in meshes]
        known = [v for v in found.values() if v is not None]
        value_range = (min(known), max(known)) if known else None

        levels: tuple[float, ...] = ()
        lines: list[ContourLine] = []
        bands: list = []
        if isopleth.between is not None:
            for area in contour_bands(meshes, values, *isopleth.between):
                rings = (area.exterior, *area.interiors)
                bands.append(tuple(physical(ring.coords) for ring in rings))
        else:
            if isopleth.value is not None:
                levels = isopleth.value
            elif value_range:
                levels = tuple(nice_levels(*value_range, isopleth.n or 5))
            for level in levels:
                for line in contour_lines(meshes, values, level):
                    lines.append(ContourLine(level, physical(line)))
        if not lines and not bands:
            if value_range is None:
                reason = f"{phase!r} is not stable in this section"
            else:
                reason = f"values are {value_range[0]:g} - {value_range[1]:g}"
            warnings.warn(f"nothing to draw for {isopleth.title!r}: {reason}", stacklevel=2)
        return Contours(isopleth, levels, tuple(lines), tuple(bands), value_range)

    def _all_contours(self, isopleths: Isopleth | Sequence[Isopleth]) -> list[Contours]:
        if isinstance(isopleths, Isopleth):
            isopleths = (isopleths,)
        return [self.contours(isopleth) for isopleth in isopleths]

    def plot(
        self,
        *,
        width: float = 170.0,
        height: float = 130.0,
        legend: Literal["below", "right"] = "below",
        title: str | None = None,
        style: Style | None = None,
        isopleths: Isopleth | Sequence[Isopleth] = (),
    ) -> matplotlib.figure.Figure:
        """Draw numbered fields and a legend of assemblages with matplotlib.

        The axes are in physical units, so more can be drawn on
        `figure.axes[0]`. Numbers of the smallest fields are left out.

        Args:
            width: Width of the section on the page in millimetres.
            height: Its height in millimetres.
            legend: `"below"` or `"right"` of the section.
            title: Replaces the default title.
            style: Colours and line weights.
            isopleths: Drawn over the section, see `Isopleth`.

        Returns:
            The created pyplot figure.

        Raises:
            MAGEMinPlottingError: If the `plot` extra is not installed.
        """
        _require("matplotlib", "numpy", "shapely")
        from magemin._render.figure import draw

        return draw(
            self,
            width=width,
            height=height,
            legend=legend,
            title=title,
            style=style,
            contours=self._all_contours(isopleths),
        )

    def to_plotly(
        self,
        *,
        style: Style | None = None,
        isopleths: Isopleth | Sequence[Isopleth] = (),
    ) -> plotly.graph_objects.Figure:
        """Draw the section as a plotly figure, to customize or embed.

        Args:
            style: Colours.
            isopleths: Drawn over the section; each can be switched off in the legend.

        Returns:
            The figure, without the phase list of the interactive page.

        Raises:
            MAGEMinPlottingError: If the `plot` extra is not installed.
        """
        _require("plotly")
        from magemin._render.interactive import to_plotly

        return to_plotly(self, style=style, contours=self._all_contours(isopleths))

    def save(self, path: str | Path, **kwargs: object) -> None:
        """Write the section to a file, in the format given by its suffix.

        `.pdf`, `.svg` and `.png` hold the figure of `plot()`; `.html` is the
        self-contained interactive page, with hover and phase highlighting.

        Args:
            path: Output file.
            **kwargs: As for `plot()`; for `.html` only `title`, `style` and
                `isopleths`.

        Raises:
            ValueError: If the suffix is none of these.
            MAGEMinPlottingError: If the `plot` extra is not installed.
        """
        path = Path(path)
        suffix = path.suffix.lower()
        if suffix == ".html":
            _require("plotly")
            from magemin._render.interactive import to_html

            contours = self._all_contours(kwargs.pop("isopleths", ()))
            path.write_text(to_html(self, contours=contours, **kwargs), encoding="utf-8")
            return
        if suffix not in _FIGURE_SUFFIXES:
            raise ValueError(f"cannot save as {suffix!r}, use .html, .pdf, .svg or .png")
        figure = self.plot(**kwargs)
        import matplotlib.pyplot as plt

        from magemin._render.figure import rc_params

        try:
            with plt.rc_context(rc_params(kwargs.get("style") or Style())):
                figure.savefig(path, dpi=300)
        finally:
            plt.close(figure)

    def show(self, interactive: bool = False, **kwargs: object) -> None:
        """Display the section.

        Args:
            interactive: If False (the default), draw the figure of `plot()` and
                call `plt.show()`. If True, write the interactive page to a
                temporary file and open it in the default web browser.
            **kwargs: As for `plot()`, or `title`, `style` and `isopleths` if
                `interactive`.

        Raises:
            MAGEMinPlottingError: If the `plot` extra is not installed.
        """
        if not interactive:
            self.plot(**kwargs)
            import matplotlib.pyplot as plt

            plt.show()
            return
        # The file is kept: the browser reads it after this method has returned.
        with tempfile.NamedTemporaryFile(
            prefix="pseudosection-", suffix=".html", delete=False
        ) as file:
            path = Path(file.name)
        self.save(path, **kwargs)
        if not webbrowser.open(path.as_uri()):
            warnings.warn(f"no web browser could be opened, the page is at {path}", stacklevel=2)


def _handle_options(
    solver: int,
    optimizer: int,
    final_newton_step: bool,
    model_variants: int | Mapping[str, int] | None,
    verbose: bool,
) -> dict[str, object]:
    return {
        "solver": solver,
        "optimizer": optimizer,
        "final_newton_step": final_newton_step,
        "model_variants": _normalize_model_variants(model_variants),
        "verbose": verbose,
    }
