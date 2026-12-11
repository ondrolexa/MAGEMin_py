"""Python interface to MAGEMin.

MAGEMin is a C package that performs Gibbs energy minimization for
thermodynamic equilibrium calculations.
"""

from magemin import bulk_rocks
from magemin._download import default_cache_dir, install
from magemin._solvus import base_phase_name, solvus_name
from magemin.core import MAGEMin, Point, multi_point_minimization
from magemin.errors import (
    BulkCompositionError,
    MAGEMinClosedHandleError,
    MAGEMinComputeError,
    MAGEMinDownloadError,
    MAGEMinError,
    MAGEMinInitError,
    MAGEMinLibraryNotFoundError,
    MAGEMinPlottingError,
)
from magemin.isopleth import ContourLine, Contours, Isopleth
from magemin.pseudosection import Boundary, Field, Pseudosection, Quality, Style
from magemin.results import (
    EquilibriumResult,
    FinalNewtonSystem,
    MetastableSolutionPhase,
    PurePhase,
    SolutionPhase,
    SolutionPhaseEvaluation,
    SolutionPhaseInfo,
    SolutionPhaseMinimum,
)

__all__ = [
    "MAGEMin",
    "Point",
    "multi_point_minimization",
    "Pseudosection",
    "Field",
    "Boundary",
    "Isopleth",
    "Contours",
    "ContourLine",
    "Quality",
    "Style",
    "bulk_rocks",
    "solvus_name",
    "base_phase_name",
    "install",
    "default_cache_dir",
    "EquilibriumResult",
    "SolutionPhase",
    "MetastableSolutionPhase",
    "PurePhase",
    "FinalNewtonSystem",
    "SolutionPhaseInfo",
    "SolutionPhaseEvaluation",
    "SolutionPhaseMinimum",
    "MAGEMinError",
    "MAGEMinLibraryNotFoundError",
    "MAGEMinInitError",
    "MAGEMinComputeError",
    "BulkCompositionError",
    "MAGEMinClosedHandleError",
    "MAGEMinDownloadError",
    "MAGEMinPlottingError",
]
