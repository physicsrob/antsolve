"""All-drive power forms. Peak volts v supply vᴴ G v / 2 watts.

Columns are the solved currents for each unit-voltage excitation. Keep
the fields complex until after interference from all drive regions.
"""

from math import pi

import numpy as np
from numpy.polynomial.legendre import leggauss

from antsolve.solvers.joint.types import ETA


def hermitian(a):
    return (a + a.conj().T) / 2


def watts(form, voltage):
    return np.vdot(voltage, form @ voltage).real / 2


def extreme_error(g, delta):
    """Exact worst relative error over nonzero complex voltage mixtures."""
    value, basis = np.linalg.eigh(g)
    if value[0] <= 0:
        raise ValueError("accepted work is not positive definite")
    # Whiten by accepted work. An error measured in ordinary volts could
    # be tiny compared with the dominant mode and swamp the weakest one.
    whitening = basis / np.sqrt(value)
    relative = whitening.conj().T @ delta @ whitening
    return np.max(np.abs(np.linalg.eigvalsh(hermitian(relative))))


def angular(order):
    """Integrate on the sphere with polar axis x and staggered azimuth."""
    x, w = leggauss(order)
    p = 2 * order + 1
    a = np.tile((np.arange(p) + 0.25) * (2 * pi / p), order)
    x = np.repeat(x, p)
    radius = np.sqrt(1 - x**2)
    n = np.column_stack((x, radius * np.cos(a), radius * np.sin(a)))
    return n, np.repeat(w, p) * (2 * pi / p)


def radiation(field, weights):
    """Form R from Cartesian far amplitudes shaped (directions, ports, 3)."""
    return np.einsum("dia,dja,d->ij", field.conj(), field, weights / ETA)


def triangle_field(solutions, directions, order):
    """Integrate solved RWG currents using a collapsed-square rule in NumPy."""
    k = solutions[0].k
    x, w = leggauss(order)
    u, v = np.meshgrid((x + 1) / 2, (x + 1) / 2, indexing="ij")
    bary = np.stack((1 - u, u * (1 - v), u * v), axis=-1).reshape(-1, 3)
    # Jacobian 2u A and RWG denominator 2A leave u on the unit square.
    weights = (np.outer(w, w) * u / 4).ravel()
    j, m = np.zeros((2, len(directions), len(solutions), 3), dtype=complex)
    for group in zip(*(s.currents for s in solutions), strict=True):
        body = group[0]
        vertices = body.surface.xyz
        labels = body.surface.mapping
        points = bary @ vertices
        offset = points[:, :, None, :] - vertices[:, None, :, :]
        position = points.reshape(-1, 3) + body.shift.numpy()
        for name, total in (("j", j), ("m", m)):
            if getattr(body, name) is None:
                continue
            coeff = np.stack([getattr(b, name).numpy() for b in group], axis=-1)
            local = np.pad(coeff, ((1, 0), (0, 0)))[np.abs(labels)] * np.sign(labels)[:, :, None]
            moment = np.einsum("fqpv,fpa,q->fqav", offset, local, weights)
            for start in range(0, len(directions), 32):
                rows = slice(start, start + 32)
                phase = np.exp((1j * k) * (directions[rows] @ position.T))
                total[rows] += (phase @ moment.reshape(len(position), -1)).reshape(
                    total[rows].shape
                )
    n = directions[:, None, :]
    field = np.cross(n, np.cross(j, n) - m)
    return (-1j * k * ETA / (4 * pi)) * field


def inward(solutions, center, half, order):
    """Integrate all complex cross terms of inward flux through a clear box."""
    x, w = leggauss(order)
    u, v = np.meshgrid(x * half, x * half, indexing="ij")
    area = np.outer(w, w).ravel() * half**2
    points, normals = [], []
    for normal in np.vstack((np.eye(3), -np.eye(3))):
        tile = u.ravel()[:, None] * np.roll(normal, 1) + v.ravel()[:, None] * np.roll(normal, 2)
        points.append(center + half * normal + tile)
        normals.append(normal * area[:, None])
    points = np.concatenate(points)
    normals = np.concatenate(normals)
    # vᴴ Q v contains E_j × H_i* for the product v_i* v_j.
    e, h = np.stack(
        [np.stack([f.numpy() for f in s.near_field(points)]) for s in solutions], axis=2
    )
    return -hermitian(np.einsum("dia,dja->ij", h.conj(), np.cross(normals[:, None, :], e)))
