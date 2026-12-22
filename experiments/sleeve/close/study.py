"""Check mutual insulation in a differential pair against infinite-cylinder matching."""

from math import pi

import numpy as np
import torch

from antsolve.solvers.joint import Jacket, TubePath, _jacket, _polarization, _sheets
from antsolve.solvers.joint.types import K_PER_HZ
from ...physics.jacket.pair import potential

A, B, D = 0.001, 0.0015, 0.0031


def evaluate(length, m, eps, order=8):
    """Charge ±1 C/m with free nonuniform metal harmonics to make each metal equipotential."""
    from antsolve.solvers.joint import _shell_pair

    bodies = tuple(
        TubePath((x, 0, 0), (0, 0, 1), (1, 0, 0)).line(length, 1).tube(A, m=m) for x in (0, D)
    )
    offset = torch.zeros(3, dtype=torch.float64)
    layers = _jacket.layers(bodies, 7.1e6 * K_PER_HZ, (Jacket(B, eps),) * 2)
    cache = {}
    trace = {i: _polarization.trace(tube) for i, tube in enumerate(bodies)}
    bound, free = _sheets.interactions(
        bodies, [offset, offset], layers, order, order, cache, k=0.0, ends=False, trace=trace
    )
    free = free.to(torch.complex128)
    body = bodies[0]
    d = _polarization.sizes(body)[0]
    g = cache[body][1][:d, :d]
    mutual = _shell_pair.gram(*bodies, A, A, offset, order=order)
    vacuum = np.block([[g, mutual], [mutual.T, g]])
    cost = _polarization.material(body, layers[0].outer_radius, order=order)
    metric = torch.block_diag(cost, cost)

    # Both jackets have the same permittivity. The load for a prescribed
    # charge is obtained *before* the charge lift to vector currents.
    def charge_energy(h, v, mat):
        return (
            (1 - eps) * v.T @ torch.linalg.solve((mat + (eps - 1) * h).to(v.dtype), v)
        ).real.numpy()

    all_terms = vacuum + charge_energy(bound, free, metric)
    w = len(cost)
    self = charge_energy(bound[:w, :w], free[:w, :d], cost)
    isolated = vacuum + np.kron(np.eye(2), self)

    def half(matrix):
        # Differential voltage in units of 1/(2π ε0). Reflection with
        # respect to the centre of each panel kills the axial linear term.
        q = np.zeros(2 * d)
        q[0], q[d] = 1, -1
        change = np.r_[1 : d - 1, d + 1 : 2 * d - 1]
        block = matrix[np.ix_(change, change)]
        if np.linalg.eigvalsh(block).min() <= 0:
            return None
        q[change] = np.linalg.solve(block, -matrix[change] @ q)
        return pi / length * (q @ matrix @ q)

    return half(all_terms), half(isolated)


if __name__ == "__main__":
    for eps in 2.3, 50.0:
        exact = potential(D / B, B / A, eps, 128)
        for length, m in ((10, 1), (10, 4), (10, 9), (100, 9)):
            joint, separate = evaluate(length, m, eps)
            print(
                f"{eps=}, {m=}, {length=} m: exact={exact:.9f}, all={joint:.9f} isolated={separate} err={abs(joint / exact - 1):.5%}",
                flush=True,
            )
            if m == 9 and length == 100:
                if joint is None or abs(joint / exact - 1) >= (0.0001 if eps == 2.3 else 0.003):
                    raise AssertionError("incorrect joint dielectric response")
                if eps == 50.0 and separate is not None:
                    raise AssertionError("isolated control missed the indefinite energy")
