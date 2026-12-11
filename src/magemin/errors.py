"""Exception hierarchy for the ``magemin`` package."""


class MAGEMinError(Exception):
    """Base class for all errors raised by this package."""


class MAGEMinLibraryNotFoundError(MAGEMinError):
    """Raised when the compiled ``libMAGEMin`` shared library cannot be located.

    Also raised when the library found predates the C API this package needs. See
    the package README for installing it (``magemin-install``) and for pointing the
    loader at a non-default location via the ``MAGEMIN_LIB_PATH`` environment variable.
    """


class MAGEMinDownloadError(MAGEMinError):
    """Raised when downloading (or building from source) the MAGEMin C library fails.

    Covers an HTTP 404 (the requested version/branch/commit doesn't exist
    upstream), other network failures, a checksum mismatch or missing platform
    in a prebuilt download, and, for source builds, ``make``/``cc`` missing from
    ``PATH`` or a non-zero exit from a build step (with its captured output).
    """


class MAGEMinInitError(MAGEMinError):
    """Raised when a database handle cannot be created.

    Covers an unrecognized database acronym (rejected before reaching the C
    library), a ``NULL`` return from ``MAGEMin_Init``, and a ``solver`` rejected by
    ``MAGEMin_SetSolver``.
    """


class MAGEMinComputeError(MAGEMinError):
    """Raised when an equilibrium computation fails or is given invalid input.

    Covers an invalid ``sys_in`` value, an unrecognized ``buffer`` name,
    ``buffer``/``buffer_value`` given without its pair, an out-of-range
    fixed-activity ``buffer_value``, a ``buffer`` rejected by
    ``MAGEMin_SetBuffer`` (valid name, but not registered for this
    database/research group), an unrecognized ``suppress_phases`` name (rejected
    by ``MAGEMin_SetSuppressedPhases``), and a ``NULL`` return from
    ``MAGEMin_ComputeEquilibrium`` -- all rejected before or by the C library.
    """


class BulkCompositionError(MAGEMinError, ValueError):
    """Raised when a bulk composition does not match the expected oxide set.

    This includes a plain sequence whose length does not match the number of
    oxides for the initialized database, and a :class:`~magemin.bulk_rocks.BulkRock`
    whose ``oxides`` do not match the database's oxide names/order.
    """


class MAGEMinClosedHandleError(MAGEMinError):
    """Raised when a :class:`~magemin.core.MAGEMin` instance is used after ``close()``."""


class MAGEMinPlottingError(MAGEMinError):
    """Raised when a :class:`~magemin.pseudosection.Pseudosection` lacks a dependency.

    Building and drawing a section needs the optional ``plot`` extra
    (``pip install magemin[plot]``).
    """
