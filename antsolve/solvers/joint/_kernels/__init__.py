"""Compiled CPU kernels of the joint solvers.

Importing this package loads Numba, so the solver modules import from it
inside the functions that need it.
"""

from numba import njit


def kernel(func):
    """Compile an entry point. Internal helpers use plain @njit."""
    try:
        return njit(cache=True, nogil=True)(func)
    except RuntimeError as exc:
        # Direct wheel imports and read-only installs can lack a cache locator.
        message = str(exc)
        if not (
            message.startswith("cannot cache function ")
            and ": no locator available for file " in message
        ):
            raise
    return njit(cache=False, nogil=True)(func)
