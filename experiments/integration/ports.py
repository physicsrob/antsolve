"""Compare solved impedances and geometry gradients on fixed test meshes.

Run python -m experiments.integration.ports > ports.csv from the checkout.
"""

import csv
from functools import lru_cache, partial
import sys

import numpy as np
import torch

from necneo import Galerkin
from necneo.solvers import sinusoidal

from .derivatives import reference
from .models import DOUBLETS, offset_pair, tilted_pair
from .study import Study
from .wire_reference import complex_t, real, vec


@lru_cache(maxsize=32768)
def _interaction(delta, u, v, S, T, a, order):
    return reference(delta, u, v, S, T, a, order=order, derivatives=False)


class _Probe(Study):
    """Retain the single-frequency system to reproduce its basis and port."""

    def prepare(self, *args, **kwargs):
        self.system = super().prepare(*args, **kwargs)
        return self.system


@torch.no_grad()
def independent(impedance, x, port, order):
    """Reintegrate every pair in extended precision on these uniform wires.

    Use the same trial coefficients but independent quadrature, matrix
    projection and NumPy linear solve. Each 1 V drive spans one segment.
    """
    probe = _Probe()
    impedance(probe, x)
    system = probe.system
    g = system.geometry
    assert system.plan.ground == -1 and system.loads is None
    assert torch.all(g.radius == g.radius[0])
    k = real(sinusoidal.K)
    centers = vec(g.center.numpy()) * k
    axes = [tuple(u) for u in vec(g.direction.numpy())]
    h = k * vec(g.length.numpy()) / 2
    radius = k * real(g.radius[0].item())
    n = len(axes)
    local = np.empty((n, 3, n, 3), dtype=complex_t)
    for i in range(n):
        for j in range(i, n):
            delta = tuple(centers[i] - centers[j])
            block = _interaction(delta, axes[i], axes[j], h[i], h[j], radius, order)
            local[i, :, j, :], local[j, :, i, :] = block, block.T
    trial = system.trial.flatten(0, 1).numpy().astype(complex_t)
    mean = system.mean[port].numpy()
    scale = 1j * real(sinusoidal.NEC2.eta) / (4 * np.arccos(real(-1)))
    matrix = trial.conj().T @ (scale * local.reshape(3 * n, 3 * n)) @ trial
    coeff = np.linalg.solve(matrix.astype(np.complex128), mean.conj())
    return 1 / (mean @ coeff)


def cases():
    for offset in (700, 725, 736, 750, 775, 800, 1000):
        x = torch.tensor(float(offset), dtype=torch.float64)
        yield f"offset-{offset}", offset_pair, x, 3, [0.1]
    for angle in (-0.5, -0.01, 0.0, 0.01, 0.5):
        x = torch.tensor(angle, dtype=torch.float64)
        yield f"tilt{angle:+g}", tilted_pair, x, 3, [0.002]
    for name, model in DOUBLETS.items():
        yield name, model.impedance, model.start(), -1, [0.25, 0.25, model.spacing_mm * 0.002]


def _centered(evaluate, x, steps):
    derivatives = []
    for direction, step in zip(torch.eye(x.numel(), dtype=x.dtype), steps, strict=True):
        d = direction.view_as(x) * step

        def slope(h):
            return (evaluate(x + h * d) - evaluate(x - h * d)).imag / (2 * h * step)

        one, half, quarter = slope(1), slope(0.5), slope(0.25)
        derivatives.append(((4 * half - one) / 3, (4 * quarter - half) / 3))
    return np.array(derivatives).T


def _compare(name, impedance, x, port, steps):
    check = partial(independent, impedance, port=port)
    coarse = check(x, order=12)
    fine = check(x, order=20)
    slope, refined = _centered(partial(check, order=16), x, steps)
    methods = {"installed": Galerkin(), "hybrid": Study()}
    if name in ("offset-700", "offset-1000"):
        methods["order-512"] = Study(partial(sinusoidal.galerkin_map, order=512))
    for method, solver in methods.items():
        point = x.clone().requires_grad_()
        z = impedance(solver, point)
        dx = torch.autograd.grad(z.imag, point)[0].reshape(-1).numpy()
        names = ("offset",) if x.ndim == 0 else ("arm", "rise", "spacing")
        if impedance is tilted_pair:
            names = ("angle",)
        for label, actual, target, finer in zip(names, dx, slope, refined, strict=True):
            yield (
                name,
                method,
                z.real.item(),
                z.imag.item(),
                fine.real,
                fine.imag,
                abs(coarse - fine),
                abs(z.item() - fine),
                label,
                "mrad" if label == "angle" else "mm",
                actual,
                target,
                abs(target - finer),
                abs(actual - target),
            )


def main():
    if np.finfo(real).nmant < 63:
        raise RuntimeError("Reintegration needs at least 64 bits of long double precision.")
    rows = csv.writer(sys.stdout, lineterminator="\n")
    rows.writerow(
        [
            "case",
            "method",
            "r_ohm",
            "x_ohm",
            "reference_r_ohm",
            "reference_x_ohm",
            "reference_change_ohm",
            "abs_z_error_ohm",
            "dimension",
            "unit",
            "dx_ohm_per_unit",
            "reference_dx_ohm_per_unit",
            "reference_dx_change",
            "abs_dx_error_ohm_per_unit",
        ]
    )
    for inputs in cases():
        rows.writerows(_compare(*inputs))
        sys.stdout.flush()


if __name__ == "__main__":
    main()
