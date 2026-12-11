"""Shared pytest fixtures for the magemin test suite."""

from collections.abc import Iterator

import pytest

from magemin import MAGEMin, _lib
from magemin.errors import MAGEMinLibraryNotFoundError


@pytest.fixture(scope="session")
def library_available() -> bool:
    """Whether libMAGEMin could be located/loaded in this environment."""
    try:
        _lib.get_library()
    except MAGEMinLibraryNotFoundError:
        return False
    return True


@pytest.fixture
def require_library(library_available: bool) -> None:
    """Skip a test if libMAGEMin isn't built."""
    if not library_available:
        pytest.skip("libMAGEMin not built; run ./scripts/build_lib.sh")


@pytest.fixture
def ig(require_library: None) -> Iterator[MAGEMin]:
    """A MAGEMin instance initialized with the 'ig' (igneous) database."""
    with MAGEMin("ig") as mg:
        yield mg


@pytest.fixture(scope="session")
def section_available() -> bool:
    """Whether the parts of the `plot` extra that build a pseudosection are installed.

    Without matplotlib, which doesn't load under the sanitizers' preloaded ASan.
    """
    try:
        import numpy  # noqa: F401
        import scipy  # noqa: F401
        import shapely  # noqa: F401
    except ImportError:
        return False
    return True


@pytest.fixture
def require_section(section_available: bool) -> None:
    """Skip a test if a pseudosection can't be built."""
    if not section_available:
        pytest.skip("run `uv sync --group dev` or `pip install magemin[plot]`")


@pytest.fixture(scope="session")
def plot_available() -> bool:
    """Whether the optional `plot` extra is installed."""
    try:
        import matplotlib
        import numpy  # noqa: F401
        import plotly  # noqa: F401
        import scipy  # noqa: F401
        import shapely  # noqa: F401
    except ImportError:
        return False
    matplotlib.use("Agg")  # headless backend, before any pyplot import
    return True


@pytest.fixture
def require_plot(plot_available: bool) -> None:
    """Skip a test if the `plot` extra isn't installed."""
    if not plot_available:
        pytest.skip("run `uv sync --group dev` or `pip install magemin[plot]`")
