"""Force cold solves or the shared wire path for comparisons with normal execution."""

from dataclasses import replace

import numpy as np

import antsolve
from antsolve import NEC2


class _SharedNEC2(NEC2):
    """Test the shared wire path on the original cuts without historical delegation."""

    def _use_installed(self, subdivisions):
        return False


def _untimed(listing):
    return [
        r
        for r in listing.splitlines()
        if not r.lstrip().startswith(("FILL=", "RUN TIME =", "CP TIME TAKEN FOR FACTORIZATION"))
    ]


def _same_measurements(result, other):
    if result.solution.multiply_loaded != other.solution.multiply_loaded:
        raise AssertionError("overlapping load warning changed")
    for name in ("currents", "patch_currents", "charge", "accepted", "loss", "radiated"):
        if getattr(result.solution, name) is None or getattr(other.solution, name) is None:
            if getattr(result.solution, name) is not getattr(other.solution, name):
                raise AssertionError(f"availability of {name} changed")
            continue
        np.testing.assert_allclose(
            getattr(result.solution, name),
            getattr(other.solution, name),
            rtol=1e-10,
            atol=1e-20 if name == "charge" else 1e-12,
        )
    np.testing.assert_allclose(result.impedances, other.impedances, rtol=1e-10, atol=1e-12)
    for a, b in zip(result.observations, other.observations, strict=True):
        np.testing.assert_array_equal(a.points, b.points)
        np.testing.assert_allclose(a.values, b.values, rtol=1e-10, atol=1e-12)


def _independent(solver, program, result):
    """Force a fresh system and drive, retaining only the same single action."""
    action = replace(
        result.execution,
        matrix_setup=True,
        new_solution=True,
        group_size=1,
        impedance_reference=None,
    )
    (cold,) = solver.execute(
        replace(program, executions=(action,)), subdivisions=result.subdivisions
    )
    _same_measurements(result, cold)


def _shared_nec2(original):
    """Run the same parsed program through the new preparation and drive boundary."""
    try:
        actions = tuple(_SharedNEC2().execute(original.program))
    except antsolve.Unsupported as exc:
        return exc.reason
    # On supplied cuts the collocation calculation uses the historical banner.
    run = antsolve.Run(original.program, actions, original.layout, 0.0)
    if _untimed(run.listing) != _untimed(original.listing) or run.artifacts != original.artifacts:
        raise AssertionError("shared wire path changed historical output")
    for a, b in zip(original.results, run.results, strict=True):
        _same_measurements(a, b)
    return "checked"
