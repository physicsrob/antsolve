"""Component test of Antsolve's dielectric operator against a measured 79.9 mm cube."""

from argparse import ArgumentParser
from math import cos, pi, radians, sin

from ..paired.native import emit

ANGLES = tuple(range(-130, 131, 10))


def predict(n, eps, order=12):
    import numpy as np
    import torch
    from antsolve.solvers.joint import fields, solid
    from antsolve.solvers.joint.types import Currents, K_PER_HZ

    k = K_PER_HZ * 2e9
    zero = torch.zeros(3, dtype=torch.float64)
    body = solid.cube([0, 0, 0], 0.07990, n)
    matrix = torch.from_numpy(solid.matrix(body, k, eps, order=order))
    # Figure 1. Work in the target frame, rotating the lab by -phi_o.
    cases = []
    drives = []
    for theta, rotation in ((90, 0), (30, -45)):
        t = radians(theta)
        b = radians(-rotation)

        def local(x, z):
            return [x * cos(b), x * sin(b), z]

        direction = local(-sin(t), cos(t))
        pol = local(cos(t), sin(t))
        cases.append((theta, b))
        drives.append(
            fields.incident(
                body, k, zero, *fields.wave(direction, pol), dielectric=True
            )
        )
    rhs = torch.stack(drives, dim=1)
    solution = torch.linalg.solve(matrix, rhs)
    residual = float((matrix @ solution - rhs).norm() / rhs.norm())
    for (theta, b), answer in zip(cases, solution.T, strict=True):
        currents = Currents(body, zero, answer[: body.n], answer[body.n :])
        phi = np.deg2rad(ANGLES) + b
        angles = np.stack((np.cos(phi), np.sin(phi), np.zeros_like(phi)), axis=1)
        # far() returns r exp(+jkr) E. Incident field strength is 1 V/m.
        field = fields.far((currents,), k, angles).numpy()
        for fig, amplitude in (
            (6 if theta == 90 else 7, field[:, 2]),
            (8, -np.sin(phi) * field[:, 0] + np.cos(phi) * field[:, 1]),
        ):
            if theta == 90 and fig == 8:
                continue
            for angle, z in zip(ANGLES, amplitude, strict=True):
                yield dict(
                    divisions=n,
                    epsilon=eps,
                    order=order,
                    figure=fig,
                    angle=angle,
                    amplitude_re=z.real,
                    amplitude_im=z.imag,
                    rcs_dBsm=10 * np.log10(4 * pi * abs(z) ** 2),
                    residual=residual,
                )


def runs(smoke):
    # Baseline, mesh and material controls. No cross-section data enter the solve.
    yield from predict(4, 2.3)
    if smoke:
        return
    for n, eps in ((6, 2.3), (8, 2.3), (8, 2.18), (8, 2.42), (8, 2.35)):
        yield from predict(n, eps)


if __name__ == "__main__":
    import torch

    torch.set_num_threads(1)
    p = ArgumentParser(description=__doc__)
    p.add_argument("--smoke", action="store_true")
    with torch.no_grad():
        emit(runs(p.parse_args().smoke))
