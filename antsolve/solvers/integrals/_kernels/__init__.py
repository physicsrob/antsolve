"""Private Numba kernels for eligible CPU wire integrals.

The caller considers these kernels for large workloads. The first availability
check imports Numba, and the kernels compile on first use without a persistent
cache.

Numba is optional at run time. `enabled` and `compiled` are the only two
places that turn a compiler failure into a fallback, and neither remembers
one: every bulk call asks again, so a repaired environment is picked up and
a broken one pays a failed import per bulk call.
"""


class Unavailable(Exception):
    """Numba could not compile a kernel for this call. The caller uses PyTorch."""


# What a broken Numba, llvmlite or NumPy pairing raises while it loads or
# first compiles. Only caught around an import or an empty kernel call.
_BROKEN = (ImportError, OSError, AttributeError, RuntimeError)


def _warn(stage, error):
    """Report an unexpected compiler failure. Default filters show it once."""
    import warnings

    warnings.warn(
        f"Numba {stage} failed ({type(error).__name__}: {error}). "
        "antsolve continues with its slower PyTorch integrals.",
        RuntimeWarning,
        stacklevel=3,
    )


def enabled() -> bool:
    """Return whether Numba loads, its JIT is enabled and the kernels import.

    A missing Numba and NUMBA_DISABLE_JIT are quiet. Any other failure to
    load warns. Nothing is compiled here.
    """
    try:
        from numba import config

        if config.DISABLE_JIT:
            return False
        from . import earth_batch  # noqa: F401
    except _BROKEN as error:
        if not (isinstance(error, ModuleNotFoundError) and error.name == "numba"):
            _warn("import", error)
        return False
    return True


def compiled(call):
    """Compile the kernel behind `call(lo, hi)` on the calling thread.

    `call(0, 0)` is an empty pair range: it types and compiles the kernel
    for the arguments that `call` holds and runs none of its pairs. So a
    failure here is the compiler's, never the arithmetic of a pair, and it
    is raised as `Unavailable` after a warning. Call only after `enabled`.
    """
    from numba.core.errors import NumbaError

    try:
        call(0, 0)
    except (NumbaError, *_BROKEN) as error:
        _warn("compilation", error)
        raise Unavailable(f"{type(error).__name__}: {error}") from error
