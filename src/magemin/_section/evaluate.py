"""Cached, thread-parallel evaluation of a phase model on the unit square."""

from collections.abc import Callable, Iterable
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass

Point = tuple[float, float]


@dataclass(frozen=True, slots=True)
class Sample:
    """The stable phases at one point.

    Attributes:
        modes: Mode of every phase, keyed by solution model; a second phase of
            the same model is `model#2`.
        names: Assigned phase names, which may depend on composition.
    """

    modes: dict[str, float]
    names: frozenset[str]


# A model returns a Sample, or a plain dict of modes whose keys are also the
# names, or None on failure.
Model = Callable[[float, float], "Sample | dict[str, float] | None"]


class Evaluator:
    """Evaluate a `Model` once per point and run tasks on a thread pool."""

    def __init__(self, model: Model, max_workers: int = 8) -> None:
        """Wrap `model`; more than about 8 workers is slower with MAGEMin."""
        self.model = model
        self.cache: dict[Point, Sample | None] = {}
        self.pool = ThreadPoolExecutor(max_workers)

    def sample(self, p: Point) -> Sample | None:
        """Return the sample at `p`, or None if the computation failed."""
        if p not in self.cache:
            result = self.model(*p)
            if isinstance(result, dict):
                result = Sample(result, frozenset(result)) if result else None
            self.cache[p] = result
        return self.cache[p]

    def map(self, fn: Callable, items: Iterable) -> list:
        """Apply `fn` to `items` on the pool, keeping order."""
        return list(self.pool.map(fn, items))

    def close(self) -> None:
        """Shut the thread pool down."""
        self.pool.shutdown()
