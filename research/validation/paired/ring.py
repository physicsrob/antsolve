"""Axial surface current half way down the 1.5 rad two-wire case, for the illustration."""

import numpy as np
import torch
from antsolve import DefaultSolver
from antsolve.solvers.joint import ring_current

from experiments.lab.bench.model import FREQUENCY, NOMINAL, port
from .native import ROOT, emit, rows


def section(body, side):
    """Sample from the facing point to the outside, at both positive and negative angles."""
    t = body.surface
    depth = NOMINAL.depth / 2
    (i,) = np.flatnonzero(
        (t.tangent[:, 2] == side)
        & (np.abs(t.origin[:, 2] + depth + side * t.length / 2) < t.length / 2)
    )
    u = (-depth - t.origin[i, 2]) * side / t.length[i]
    pos, _, e1, e2 = t.frame(i, u)
    np.testing.assert_allclose(pos, (side * 0.00635, 0, -depth), atol=1e-12)
    # Each internal ring stores the Fourier coefficients of axial current.
    p = 1 + 2 * t.m
    j = body.j.numpy()
    coeff = (1 - u) * j[(i - 1) * p : i * p] + u * j[i * p : (i + 1) * p]
    coeff[0] += 4 * u * (1 - u) * j[i - t.panels]
    angle = np.arange(360) * np.pi / 180
    normals = np.stack(
        (-side * np.cos(angle), np.sin(angle), np.zeros_like(angle)), axis=1
    )
    phi = np.arctan2(normals @ e2, normals @ e1)
    axial = sum(
        c * (np.sin if k % 2 == 0 and k else np.cos)(((k + 1) // 2) * phi)
        for k, c in enumerate(coeff)
    )
    np.testing.assert_allclose(
        axial.mean(), ring_current(body, i, u).item(), rtol=1e-10
    )
    np.testing.assert_allclose(axial[1:180], axial[:180:-1], rtol=1e-8)
    return axial / (2 * np.pi * t.a)


@torch.no_grad()
def density():
    torch.set_num_threads(1)
    (trial,) = [
        r
        for r in rows(ROOT / "experiments/lab/bench/predictions.csv")
        if r["trial"] == "nominal" and float(r["beta_h"]) == 1.5
    ]
    result = (
        DefaultSolver()
        .prepare_surfaces(
            port(1.5, NOMINAL), frequency_hz=FREQUENCY, order=NOMINAL.order
        )
        .solve()
    )
    np.testing.assert_allclose(
        result.impedance.item(),
        complex(float(trial["Zdrive_re"]), float(trial["Zdrive_im"])),
        rtol=1e-9,
    )
    left, right = (section(result.currents[0], side) for side in (-1, 1))
    np.testing.assert_allclose(left, right, rtol=1e-8)
    for angle in range(0, 181, 5):
        yield dict(deg_from_facing=angle, axial_A_m=abs(right[angle]))


if __name__ == "__main__":
    emit(density())
