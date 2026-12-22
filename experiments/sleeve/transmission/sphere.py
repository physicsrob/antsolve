"""Measure the spurious Coulomb field of a transparent dielectric interface."""

import numpy as np
import torch

from antsolve.solvers.joint import fields, solid
from antsolve.solvers.joint.integrals import smooth_rule
from antsolve.solvers.joint.types import ETA, Currents

RADIUS = 0.1
K = 0.01 / RADIUS
PROBE = np.array([2 * RADIUS, 0, 0])


def static(surface, j, m):
    """Return scattered Ex from J alone and from J plus M in V/m."""
    rule = smooth_rule(6)
    points = rule[:, :3] @ surface.xyz
    delta = PROBE - points
    weight = rule[:, 3] / (4 * np.pi * np.linalg.norm(delta, axis=-1) ** 3)
    # Each signed RWG half has unit integrated surface divergence.
    labels = surface.mapping
    flux = j[np.abs(labels) - 1] * np.sign(labels)
    charge = (1j * ETA / K) * flux.sum(axis=1)
    electric = np.sum(weight * charge[:, None] * delta[:, :, 0])
    # m is M/eta. The area cancels against the RWG denominator 2A.
    flux = m[np.abs(labels) - 1] * np.sign(labels)
    basis = (points[:, :, None, :] - surface.xyz[:, None, :, :]) / 2
    current = np.einsum("fa,fqav->fqv", flux, basis)
    magnetic = ETA * np.sum(weight * np.cross(delta, current)[:, :, 0])
    return electric, electric + magnetic


def measure(epsilon, level):
    surface = solid.sphere([0, 0, 0], RADIUS, level, match_volume=True)
    shift = torch.zeros(3, dtype=torch.float64)
    rhs = fields.incident(surface, K, shift, [0, 0, -1], [1, 0, 0], dielectric=True)
    matrix = solid.matrix(surface, K, epsilon, order=10, loop_correction=True)
    j, m = np.split(np.linalg.solve(matrix, rhs.numpy()), 2)
    body = Currents(surface, shift, torch.from_numpy(j), torch.from_numpy(m))
    full = fields.near((body,), K, PROBE[None])[0][0, 0].item()
    return (*static(surface, j, m), full)


def main():
    print("eps  level   |Ex| from J    |Ex| from J+M    |Ex| full wave   (V/m)")
    for epsilon in (1, 4):
        factor = 2 * (RADIUS / PROBE[0]) ** 3 / (epsilon + 2)
        charge = epsilon * factor
        scattered = (epsilon - 1) * factor
        for level, tolerance in ((1, 1e-3), (4, 1e-4)):
            values = measure(epsilon, level)
            print(f"{epsilon:3}  {level:5} " + " ".join(f"{abs(x):16.8g}" for x in values))
            # Test complex amplitudes, including any unexpected phase.
            np.testing.assert_allclose(
                values, (charge, scattered, scattered), rtol=0, atol=tolerance
            )
            if epsilon == 1:
                np.testing.assert_allclose(values[1:], 0, rtol=0, atol=5e-6)


if __name__ == "__main__":
    main()
