"""Power from the coherent sum of the volume and wire far fields."""

import numpy as np
from scipy.special import j0, jv, roots_legendre

from .wire import arm_transform, phase, tube


def radiated(dipole, grid, result, *, chi=1.0, order=16):
    # By reflection the intensity is even in y and z.
    node, weight = roots_legendre(order)
    u = (node + 1) / 2
    phi = (node + 1) * (np.pi / 2)
    trans = np.sqrt(1 - u**2)
    x = np.outer(trans, np.cos(phi)).ravel()
    y = np.outer(trans, np.sin(phi)).ravel()
    z = np.repeat(u, order)
    direction = np.stack((x, y, z))
    k = dipole.k
    px = phase(grid.x, k * x, grid.linear)
    py = phase(grid.y, k * y, grid.linear)
    pz = phase(grid.z, k * z, grid.linear)
    moments = []
    for i, e in enumerate(result.field):
        # E uses orthonormal sums over the four image cells.
        sy = py - py.conj() if i == 1 else py + py.conj()
        sz = pz + pz.conj() if i == 2 else pz - pz.conj()
        moments.append(np.einsum("abc,an,bn,cn->n", e, px, sy, sz, optimize=True))
    total = (0.5j * k * chi / tube.ETA) * np.array(moments)
    length = dipole.half_length_m
    q = k * length * u
    if result.point:
        axial = length * (arm_transform(q, len(result.current)) @ result.current)
    else:
        n = tube.orders(len(result.current))
        axial = np.pi * length * (result.current * n) @ jv(n[:, None], q) / q
    total[2] += np.repeat(axial * j0(k * dipole.radius_m * trans), order)
    far = total - direction * (direction * total).sum(0)
    return (
        k**2 * tube.ETA / (32 * np.pi) * np.outer(weight, weight).ravel() @ (abs(far) ** 2).sum(0)
    )
