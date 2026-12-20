"""Independent electrostatic pulse model in metres, volts and coulombs."""

from math import pi

import numpy as np


def _parallel(x, d):
    return x * np.arcsinh(x / d) - np.hypot(x, d)


def _rectangle(x, y, a):
    r = np.sqrt(x * x + y * y + a * a)
    return (
        x * np.arcsinh(y / np.hypot(x, a))
        + y * np.arcsinh(x / np.hypot(y, a))
        - a * np.arctan(x * y / (a * r))
    )


def _potential(start, stop, radius, axis):
    """Mean reduced Coulomb kernel on every pair of axial intervals."""
    length = np.linalg.norm(stop - start, axis=1)
    p, q = np.minimum(start, stop), np.maximum(start, stop)
    h = len(p)
    matrix = np.empty((h, h))
    for i in range(h):
        along = axis[i]
        across = 1 - along
        parallel = axis == along
        d = p[:, across] - p[i, across]

        def fields(a):
            b = np.hypot(d, a)
            pair = (
                _parallel(q[:, along] - p[i, along], b)
                + _parallel(p[:, along] - q[i, along], b)
                - _parallel(q[:, along] - q[i, along], b)
                - _parallel(p[:, along] - p[i, along], b)
            )
            x, y = p[:, along] - p[i, along], p[:, across] - p[i, across]
            step = q[:, across] - p[:, across]
            pair[~parallel] = (
                _rectangle(x, y + step, a)
                - _rectangle(x - length[i], y + step, a)
                - _rectangle(x, y, a)
                + _rectangle(x - length[i], y, a)
            )[~parallel]
            return pair

        matrix[i] = (fields(radius) + fields(radius[i])) / (2 * length[i] * length)
    return (matrix + matrix.T) / 2


def electrostatic(side, n, arm, feed):
    """No spline basis or full-wave reaction blocks. Use pulse charge and linear current."""
    starts, stops = [], []
    corners = np.array([[-0.5, 0.2], [0.5, 0.2], [0.5, 1.2], [-0.5, 1.2], [-0.5, 0.2]]) * side
    grid = np.array([[-0.5, 0], [-0.005, 0], [0.005, 0], [0.5, 0]])
    for points, steps in ((corners, (n,) * 4), (grid, (arm, feed, arm))):
        for j, count in enumerate(steps):
            ends = np.linspace(points[j], points[j + 1], count + 1)
            starts.extend(ends[:-1])
            stops.extend(ends[1:])
    p, q = np.array(starts), np.array(stops)
    mid = (p + q) / 2
    delta = q - p
    direction = np.argmax(np.abs(delta), axis=1)
    loop = np.arange(len(p)) < 4 * n
    radius = np.where(loop, side / 1000, 1e-3)
    g = _potential(p, q, radius, direction)
    # Potential is constant on the loop and on each arm. A uniform
    # impressed field in the feed gives the linear transition.
    phi = np.where(loop, 0, np.clip(mid[:, 0] / 0.01, -0.5, 0.5))
    b = np.column_stack((loop, ~loop))
    z = np.block([[g, b], [b.T, np.zeros((2, 2))]])
    eps = 1 / (4 * pi * 1e-7 * 299792458**2)
    charge = np.linalg.solve(z, np.r_[phi, 0.0, 0.0])[:-2] * (4 * pi * eps)
    # I/(j omega) recovered from interval charge differences. A common
    # additive current on the square is fixed by zero total linked flux.
    edges = np.r_[0.0, -np.cumsum(charge)]
    edges[4 * n :] -= edges[4 * n]
    average = (edges[:-1] + edges[1:]) / 2
    inductance = (delta[loop] @ delta.T) * g[loop]
    magnetic = inductance.sum(0)
    shift = -(magnetic @ average) / magnetic[loop].sum()
    return dict(
        side=side, cuts=n, arm=arm, feed=feed, imag_pA_Hz=(edges[n // 2] + shift) * 2 * pi * 1e12
    )
