"""Recover a straight routed tube's three-dimensional polarization current."""

from dataclasses import dataclass
from unittest.mock import patch

import numpy as np
import torch

from antsolve import DefaultSolver
from antsolve.solvers._conventions import ETA, K_PER_HZ
from antsolve.solvers.joint import Jacket, _jacket, _polarization, _sheets

from .. import static
from ..axial.routed import CASES, EPS, MESHES, make_port
from ..extension import recover


@dataclass
class Current:
    a: float
    b: float
    k: float
    length: np.ndarray
    metal: np.ndarray
    projected: np.ndarray
    flux: np.ndarray
    local: np.ndarray
    z: complex
    bare: complex
    heat: float
    electrostatic: complex
    mutual: complex

    def profiles(self, t):
        """Coefficients of kP in the transverse and axial radial bases at fixed t."""
        tr, ax = _polarization._station(1, self.a / self.length, t)
        radial = np.einsum("nij,nj->ni", tr.numpy(), self.flux)
        axial = self.flux @ ax.numpy().T
        return self.k * radial, self.k * axial


def quadratic(values, n):
    """Return local coefficients of the left hat, right hat and bubble."""
    nodes = np.pad(values[: n - 1], (1, 1))
    result = np.stack((nodes[:-1], nodes[1:], values[n - 1 :]), axis=1)
    np.testing.assert_allclose(result, result[::-1, [1, 0, 2]], atol=1e-7, rtol=1e-7)
    return result[n // 2 :]


def solve(grid):
    """Read the field at the solver's ordinary back substitution, normalized to 1 A."""
    length, span, hz, a, b = CASES["wide"]
    k = hz * K_PER_HZ
    n, parts, order = MESHES[grid]
    port = make_port(length, span, a, n, parts)
    tube = port.surface
    problem = DefaultSolver().prepare_surfaces(port, frequency_hz=hz, order=order)
    bare = problem.solve().impedance.item()
    eps = EPS["lossy"]
    captured = []
    original = _jacket.Elimination.recover

    def capture(op, equivalent):
        current, heat = original(op, equivalent)
        y = op.field[:, :-1] @ equivalent + op.field[:, -1:]
        captured.append((current, equivalent - current, (eps - 1) * y, op.metrics[0]))
        return current, heat

    with patch.object(_jacket.Elimination, "recover", capture):
        state = problem.solve(jacket=Jacket(b, eps))
    z = state.impedance.item()
    heat = state.jacket_losses[0].item() * abs(z) ** 2
    ((*values, metric),) = captured
    j, projected, p = (v.numpy().ravel() * z for v in values)
    loss = -0.5 * ETA * k * eps.imag / abs(eps - 1) ** 2
    np.testing.assert_allclose(heat, loss * np.vdot(p, metric.numpy() @ p).real, rtol=1e-10)
    flux = recover(tube, b, p, order=order)
    x = torch.tensor(b, dtype=torch.float64)
    sides = _polarization.trace(tube, x, ends=True)
    local = np.array(
        [
            -2 * j @ _jacket._inductance(tube, x).numpy() @ projected,
            p @ _jacket._radial(tube, x, k, sides).numpy() @ p,
        ]
    )
    # Extract the projected cosine vector coupling from the bare metal
    # matrix by adding back its scalar potential. Reassemble the full
    # stationary reaction, including material and both local corrections.
    snapshot = problem._metal[0]
    air = problem._reactions._metal(snapshot, None).numpy()
    cosine = _sheets.gram(snapshot, x, order, problem._jacket_grams, k=k, ends=True).numpy()
    div = _sheets.divergence(tube, k).numpy()
    d = len(div)
    cross = (div @ j) @ cosine[:d, :d] @ (div @ projected)
    mutual = 2j * (j @ air.imag @ projected + ETA * k * cross)
    h = j + projected
    charge = -(sides.numpy() @ p)
    charge[:d] += div @ j
    source = div @ h
    terms = source @ cosine[:d, :d] @ source - charge @ cosine @ charge
    terms += local.sum() - p @ metric.numpy() @ p / (eps - 1)
    np.testing.assert_allclose(h @ air @ h + 1j * ETA * k * terms, z, atol=1e-7, rtol=0)
    gram = _sheets.gram(tube, x, order, {}, k=0, ends=True)
    baseline = static.solve(problem, Jacket(b, eps), gram=gram, trace=sides, metric=metric)
    half = tube.panels // 2
    metal, image = (quadratic(v, 2 * half) for v in (j, projected))
    return Current(
        a,
        b,
        k,
        tube.length[half:],
        metal,
        image,
        flux[half:],
        local,
        z,
        bare,
        heat,
        baseline.impedance.item(),
        mutual,
    )
