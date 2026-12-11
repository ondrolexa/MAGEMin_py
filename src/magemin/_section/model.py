"""Evaluate MAGEMin over a section's axes."""

import dataclasses
import itertools
import threading
from collections.abc import Mapping, Sequence

from magemin._section.axes import AxisMapping
from magemin._section.evaluate import Point, Sample
from magemin._solvus import base_phase_name, solvus_name
from magemin.core import MAGEMin
from magemin.errors import MAGEMinComputeError
from magemin.results import EquilibriumResult

# Solution models whose compositions can coexist as two phases (without the
# version suffix the "all" database adds).
_SPLITTING = frozenset(
    ("amp", "cpx", "dio", "fsp", "ilm", "ilmm", "mu", "nph", "oamp", "occm", "sp", "spl")
)
# A second composition counts as missed above this driving force (kJ per formula unit).
_DRIVING_FORCE = 5e-3
# Mode given to a missed composition, which only has to be small and positive.
_MISSED_MODE = 1e-3


def _starts(n: int) -> list[tuple[float, ...]]:
    """Starting compositions for the driving force of a model with `n` variables.

    The corners of the composition box for a few variables; for many, too
    numerous, the two diagonal ends, the middle and one raised variable each.
    """
    if n <= 5:
        return list(itertools.product((0.15, 0.85), repeat=n))
    raised = [tuple(0.85 if i == j else 0.3 for i in range(n)) for j in range(n)]
    return [(0.15,) * n, (0.5,) * n, (0.85,) * n, *raised]


def _numbered(labels: list[str]) -> list[str]:
    """Suffix repeats as `x#2`, `x#3`, keeping order."""
    seen: dict[str, int] = {}
    out = []
    for label in labels:
        seen[label] = seen.get(label, 0) + 1
        out.append(label if seen[label] == 1 else f"{label}#{seen[label]}")
    return out


def phase_sample(
    database: str,
    names: Sequence[str],
    modes: Sequence[float],
    merge: Sequence[str] = (),
    mb_cpx: int = 0,
) -> Sample:
    """Turn the phases MAGEMin reports into a `Sample`.

    Args:
        database: Database acronym.
        names: Assigned phase names.
        modes: Their modes.
        merge: Solution models shown as one phase under the model's name,
            however many compositions of them coexist.
        mb_cpx: The `mbCpx` model variant, which `base_phase_name` needs.

    Returns:
        The sample, keyed by solution model.
    """
    phases = []
    merged: dict[str, float] = {}
    for name, mode in zip(names, modes, strict=True):
        model = base_phase_name(database, name, mb_cpx)
        if model in merge:
            merged[model] = merged.get(model, 0.0) + mode
        else:
            phases.append((model, -mode, name))
    phases += [(model, -mode, model) for model, mode in merged.items()]
    # Largest first within a model, so that `model#2` is the one that vanishes.
    phases.sort()
    keys = _numbered([m for m, _, _ in phases])
    return Sample(
        {key: -mode for key, (_, mode, _) in zip(keys, phases, strict=True)},
        frozenset(_numbered(sorted(name for _, _, name in phases))),
    )


class MageminModel:
    """The model `(u, v) -> Sample | None` of one section.

    Every thread gets its own `MAGEMin` handle; `close()` frees them all. The
    raw phase names and modes are cached, so that models differing only in
    `merge` share their minimizations.
    """

    def __init__(
        self,
        database: str,
        mapping: AxisMapping,
        *,
        merge: Sequence[str] = (),
        options: Mapping[str, object] | None = None,
        cache: dict[Point, tuple | None] | None = None,
        results: dict[Point, EquilibriumResult | None] | None = None,
        check_solvus: bool = False,
        missed: set[Point] | None = None,
    ) -> None:
        """Set up the model.

        Args:
            database: Database acronym.
            mapping: The section's axes.
            merge: As for `phase_sample`.
            options: Keyword arguments of `MAGEMin`.
            cache: Raw results of an earlier model with the same mapping and options.
            results: Full results of such a model, see `result`.
            check_solvus: Look for second compositions of a solution model that
                MAGEMin missed, see `_missed`. Models differing in this must
                not share their `cache`.
            missed: The points of `cache` where one was found.

        Raises:
            ValueError: If `check_solvus` is asked for a database without the
                solution-phase calls.
        """
        if check_solvus and database.startswith("sb"):
            raise ValueError(f"check_solvus needs a tc database, not {database!r}")
        self.database = database
        self.check_solvus = check_solvus
        self.missed = set() if missed is None else missed
        self.mapping = mapping
        self.merge = tuple(merge)
        self.options = dict(options or {})
        self.cache = {} if cache is None else cache
        self.results = {} if results is None else results
        variants = self.options.get("model_variants") or {}
        self.mb_cpx = int(variants.get("mbCpx", -1) == 1)
        self._local = threading.local()
        self._handles: list[MAGEMin] = []

    def _handle(self) -> MAGEMin:
        mg = getattr(self._local, "mg", None)
        if mg is None:
            mg = self._local.mg = MAGEMin(self.database, **self.options)
            self._handles.append(mg)
        return mg

    def compute(self, u: float, v: float, *, light: bool = False) -> EquilibriumResult:
        """Return MAGEMin's full result at `(u, v)`."""
        point = self.mapping.to_point(u, v)
        return self._handle().compute(
            point.P,
            point.T,
            point.bulk,
            point.sys_in,
            buffer=point.buffer,
            buffer_value=point.buffer_value,
            suppress_phases=point.suppress_phases,
            light=light,
            name_solvus=True,
        )

    def result(self, u: float, v: float) -> EquilibriumResult | None:
        """Return the full result at `(u, v)`, cached, or None if the computation failed.

        Metastable phases are dropped, to keep the cache small.
        """
        if (u, v) not in self.results:
            result = self.compute(u, v)
            ok = result.status == 0 and result.ph
            self.results[u, v] = dataclasses.replace(result, metastable_phases=()) if ok else None
        return self.results[u, v]

    def _missed(self, result: EquilibriumResult) -> list[str]:
        """Names of compositions that should be stable but are not in `result`.

        MAGEMin sometimes finds only one of two coexisting compositions of a
        model. That shows as a positive driving force of the model, which has to
        be asked for right after `result` was computed on this thread.
        """
        mg = self._handle()
        models = [base_phase_name(self.database, name, self.mb_cpx) for name in result.ph]
        found = []
        for model in dict.fromkeys(models):
            if models.count(model) != 1 or model.partition("_")[0] not in _SPLITTING:
                continue
            n = len(mg.solution_phase_info(model).variable_names)
            try:
                best = mg.max_driving_force(model, starts=_starts(n))
            except MAGEMinComputeError:
                continue
            if best.driving_force > _DRIVING_FORCE:
                found.append(solvus_name(self.database, model, best.xeos))
        return found

    def __call__(self, u: float, v: float) -> Sample | None:
        """Return the stable phases at `(u, v)`, or None if the computation failed."""
        if (u, v) not in self.cache:
            result = self.compute(u, v, light=True)
            raw = None
            if result.status == 0 and result.ph:
                raw = (tuple(result.ph), tuple(result.ph_frac))
                if self.check_solvus and (missed := self._missed(result)):
                    self.missed.add((u, v))
                    raw = (raw[0] + tuple(missed), raw[1] + (_MISSED_MODE,) * len(missed))
            self.cache[u, v] = raw
        raw = self.cache[u, v]
        if raw is None:
            return None
        return phase_sample(self.database, *raw, self.merge, self.mb_cpx)

    def close(self) -> None:
        """Free the handles. The model can still be used; it makes new ones."""
        for mg in self._handles:
            mg.close()
        self._handles = []
        self._local = threading.local()
