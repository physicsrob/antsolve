"""Dual polarization responses of Eyraud's tilted cube, before any antenna mixing."""

from math import pi, sin, cos

from ..paired.native import emit


def predict(n):
    import numpy as np
    import torch
    from antsolve.solvers.joint import fields, solid
    from antsolve.solvers.joint.types import Currents, K_PER_HZ

    k = K_PER_HZ * 2e9
    zero = torch.zeros(3, dtype=torch.float64)
    body = solid.cube([0, 0, 0], 0.07990, n)
    matrix = torch.from_numpy(solid.matrix(body, k, 2.3, order=12))
    # Incidence 30 degrees, cube rotated -45 degrees. Work in the target frame.
    t, b = pi / 6, pi / 4
    x = np.array([cos(b), sin(b), 0])
    y = np.array([-sin(b), cos(b), 0])
    z = np.array([0.0, 0.0, 1.0])
    direction = -sin(t) * x + cos(t) * z
    drives = [
        fields.incident(body, k, zero, direction, pol, dielectric=True)
        for pol in (cos(t) * x + sin(t) * z, y)
    ]
    rhs = torch.stack(drives, dim=1)
    solution = torch.linalg.solve(matrix, rhs)
    if float((matrix @ solution - rhs).norm() / rhs.norm()) > 1e-9:
        raise ArithmeticError("large cube residual")

    # One extra point on either end lets both registration controls use all 27 angles.
    angles = np.arange(-140, 141, 10)
    phi = np.deg2rad(angles) + b
    directions = np.column_stack((np.cos(phi), np.sin(phi), 0 * phi))
    values = {}
    for label, column in zip(("t", "p"), solution.T, strict=True):
        currents = Currents(body, zero, column[: body.n], column[body.n :])
        far = fields.far((currents,), k, directions).numpy()
        values[label + "t"] = far[:, 2]
        values[label + "p"] = -np.sin(phi) * far[:, 0] + np.cos(phi) * far[:, 1]
    for j, angle in enumerate(angles):
        row = dict(divisions=n, angle=angle)
        for key, response in values.items():
            row[key + "_re"] = f"{response[j].real:.12g}"
            row[key + "_im"] = f"{response[j].imag:.12g}"
        yield row


if __name__ == "__main__":
    import torch

    torch.set_num_threads(1)
    with torch.no_grad():
        emit(r for n in (4, 6) for r in predict(n))
