"""The fields and lines of a section, in unit-square coordinates."""

from dataclasses import dataclass, field

import shapely
from shapely.geometry import Polygon

from magemin._section.evaluate import Point


@dataclass
class Field:
    """One stability field.

    Attributes:
        assemblage: Assigned phase names, sorted.
        models: Phase keys by solution model, sorted; the phase rule is about these.
        polygon: The field in unit-square coordinates.
    """

    assemblage: tuple[str, ...]
    models: tuple[str, ...]
    polygon: Polygon


@dataclass
class Boundary:
    """The line shared by two fields.

    Attributes:
        points: The polyline.
        name_only: Only assigned names differ; no phase appears or disappears.
    """

    points: list[Point]
    name_only: bool


@dataclass
class Section:
    """A built pseudosection.

    Attributes:
        fields: The stability fields, partitioning the unit square.
        boundaries: The lines between them.
        report: Quality and cost figures from the build.
    """

    fields: list[Field]
    boundaries: list[Boundary]
    report: dict = field(default_factory=dict)


def neighbours(faces: list) -> dict[tuple[int, int], object]:
    """Shared linework of every pair of faces that touch along a line."""
    tree = shapely.STRtree(faces)
    out = {}
    for i, face in enumerate(faces):
        for j in tree.query(face, predicate="intersects"):
            j = int(j)
            if j > i:
                shared = face.boundary.intersection(faces[j].boundary)
                if shared.length > 0:
                    out[i, j] = shared
    return out
