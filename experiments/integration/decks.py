"""Refine the integration on existing wire decks while preserving the trial basis."""

from argparse import ArgumentParser
import csv
from functools import partial
import sys

import numpy as np
import torch

from experiments.solvers import coverage
from antsolve import parse_program
from antsolve.kernels import Plan
from antsolve.solvers import sinusoidal

from .derivatives import reference

from .pairs import _partitioned
from .study import LineControl, Study, hybrid


def _errors(reference, candidate):
    """Check the schedule, report shapes and finite values before comparing numbers."""
    coverage.compare(reference, candidate, historical=False)
    current, absolute, scaled = 0.0, 0.0, 0.0
    for a, b in zip(reference.results, candidate.results, strict=True):
        x, y = a.solution.currents, b.solution.currents
        current = max(current, np.linalg.norm(x - y) / max(1e-14, np.linalg.norm(x)))
        for z, w in zip(a.impedances, b.impedances, strict=True):
            absolute = max(absolute, abs(w - z))
            scaled = max(scaled, abs(w - z) / max(1, abs(z)))
    return current, absolute, scaled


def programs():
    """The wire decks covered by the reduced-kernel study."""
    for case in coverage.cases():
        program = parse_program(case.data, dialect=case.dialect)
        actions = program.executions
        size = max(action.model.n for action in actions)
        if not size or set(coverage.features(program)) & {"GF", "WG", "EK", "KH", "GN0", "GN2"}:
            continue
        yield case, size, len(actions)


def audit():
    # Two instead of one interval per axis, with no parallel shortcut.
    rule = partial(_partitioned, endpoints=False, factor=2)
    refined = Study(partial(hybrid, rule=rule))
    for case, size, actions in programs():

        def run(solver):
            return solver.simulate(case.data, dialect=case.dialect)

        check = run(refined)
        baseline = _errors(check, run(LineControl()))
        candidate = _errors(check, run(Study()))
        yield case.name, size, actions, *baseline, *candidate


def check299():
    """Independent Toeplitz calculation for the largest observed refinement change."""
    from .wire_reference import real

    case = next(c for c in coverage.cases() if c.name == "public/test299")
    plan = Plan(parse_program(case.data).executions[0].model)
    g, n = plan.geometry(), plan.n
    assert n == 299 and plan.ground == 1 and torch.all(g.direction[:, 0] == 1)
    trial = sinusoidal._trial(plan, g)
    mean = sinusoidal.means(g, trial)[n // 2]
    t = trial.flatten(0, 1)
    k = real(sinusoidal.K)
    S = k * real(g.length[0].item()) / 2
    a = k * real(g.radius[0].item())
    z = 2 * k * real(g.center[0, 2].item())
    u = [1, 0, 0]
    i = np.arange(n)
    lag = i[:, None] - i
    # One uniform line parallel to its image. Only center separation matters.
    for order in (16, 24):

        def pair(j, height):
            return reference([2 * S * j, 0, height], u, u, S, S, a, order=order, derivatives=False)

        h = np.array([pair(j, 0) - pair(j, z) for j in i])
        h *= 1j * real(sinusoidal.NEC2.eta) / (4 * np.arccos(real(-1)))
        local = h[abs(lag)]
        local = np.where((lag < 0)[..., None, None], local.swapaxes(-1, -2), local)
        local = local.transpose(0, 2, 1, 3).reshape(3 * n, 3 * n)
        local = (local + local.T) / 2
        basis = t.numpy().astype(np.clongdouble)
        restricted = basis.conj().T @ local @ basis
        v = np.linalg.solve(restricted.astype(np.complex128), mean.numpy().conj())
        yield f"reference-{order}", 1 / (mean.numpy() @ v)
        # Keep these same integrals but round before the two dense projections.
        rounded = torch.from_numpy(local.astype(np.complex128))
        v = torch.linalg.solve(t.mH @ rounded @ t, mean.conj())
        yield f"rounded-{order}", 1 / (mean @ v).item()
    rule = partial(_partitioned, endpoints=False, factor=2)
    for name, solver in (
        ("galerkin", LineControl()),
        ("hybrid", Study()),
        ("refined", Study(partial(hybrid, rule=rule))),
    ):
        yield name, solver.simulate(case.data).results[0].impedances[0]


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--test299", action="store_true")
    if parser.parse_args().test299:
        rows = csv.writer(sys.stdout, lineterminator="\n")
        rows.writerow(["method", "r_ohm", "x_ohm"])
        rows.writerows((name, z.real, z.imag) for name, z in check299())
        sys.exit(0)

    rows = csv.writer(sys.stdout, lineterminator="\n")
    rows.writerow(
        [
            "case",
            "max_wire_segments",
            "actions",
            "galerkin_current_ratio",
            "galerkin_z_ohm",
            "galerkin_scaled_z",
            "hybrid_current_ratio",
            "hybrid_z_ohm",
            "hybrid_scaled_z",
        ]
    )
    for row in audit():
        rows.writerow(row)
        sys.stdout.flush()
