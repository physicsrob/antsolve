"""Prospective PEC diagnostics on the unmodified inputs in fixtures.py."""

import csv
from functools import cache
import sys

import numpy as np

from antsolve.kernels import Plan, fields

from .fixtures import cases, groups

# Each tuple gives column prefix, axial order per half and outward offset in m.
RULES = (("", 8, 0.0), ("low_", 4, 0.0), ("offset_", 8, 1e-8))


@cache
def rule(order):
    t, weights = np.polynomial.legendre.leggauss(order)
    angle = np.arange(2 * order) * np.pi / order
    return (1 + t) / 2, weights / 2, np.cos(angle), np.sin(angle)


def probes(center, tangent, length, radius, order, offset):
    """Probe an open cylinder. Sample each half in log distance from its end."""
    if length <= 4 * radius or radius <= 0:
        raise ValueError("No eligible cylinder")
    u, weights, cosine, sine = rule(order)
    seed = np.eye(3)[np.argmin(abs(tangent))]
    x = seed - (seed @ tangent) * tangent
    x /= np.linalg.norm(x)
    y = np.cross(tangent, x)
    basis = np.stack([x, y, tangent])
    if not np.allclose(basis @ basis.T, np.eye(3), atol=1e-13, rtol=0):
        raise ValueError("Invalid local frame")
    normal = cosine[:, None] * x + sine[:, None] * y

    span = np.log(length / (4 * radius))
    distance = 2 * radius * np.exp(u * span)
    axial = np.concatenate([distance - length / 2, length / 2 - distance])
    points = center + axial[:, None, None] * tangent + (radius + offset) * normal
    # Keep nominal area weights when approaching the boundary from outside.
    area = (np.pi * radius / order) * np.tile(distance * span * weights, 2)
    return points, normal, area


def integrals(e, h, tangent, normal, area):
    """Return two integrated squared field components in V² and two fluxes in W."""
    along = e @ tangent
    around = np.sum(e * np.cross(tangent, normal), axis=-1)
    p = 0.5 * np.sum(np.cross(e, h.conj()).real * normal, axis=-1)
    data = np.stack([abs(along) ** 2, abs(around) ** 2, abs(p), p])
    return data.sum(axis=-1) @ area


def ranks(values):
    """Return one-based ranks, breaking 12-significant-digit ties by group ID."""
    if not np.isfinite(values).all():
        raise ValueError("Nonfinite prediction")
    rounded = [float(f"{v:.12g}") for v in values]
    order = np.argsort(-np.asarray(rounded), kind="stable")
    return np.argsort(order) + 1


def predict(name, model):
    members = groups(name)
    keys = [(w.tag, i) for w in model.wires for i in range(1, w.n + 1)]
    index = {key: k for k, key in enumerate(keys)}
    requested = [member for group in members for member in group]
    if (
        len(index) != model.n
        or len(requested) != len(set(requested))
        or not set(requested) <= index.keys()
        or set(requested).intersection((tag, i) for tag, i, _ in model.sources)
    ):
        raise ValueError("Invalid group membership")
    plan = Plan(model)
    g = plan.geometry()
    abc = plan.solve(g)[-1]
    wavelength = g.wavelength.item()
    rows = [dict(case=name, group=k) for k in range(1, len(members) + 1)]
    for prefix, order, offset in RULES:
        readings = np.zeros((len(members), 4))
        for k, group in enumerate(members):
            for member in group:
                j = index[member]
                center = g.center[j].numpy() * wavelength
                tangent = g.direction[j].numpy()
                length = g.length[j].item() * wavelength
                radius = g.radius[j].item() * wavelength
                points, normal, area = probes(center, tangent, length, radius, order, offset)
                e, h = fields(g, abc, points.reshape(-1, 3), plan=plan)
                readings[k] += integrals(
                    e.reshape(points.shape), h.reshape(points.shape), tangent, normal, area
                )
        axial, around, absolute, signed = readings.T
        values = dict(
            rank=ranks(axial + around),
            flux_rank=ranks(absolute),
            axial_V2=axial,
            circumferential_V2=around,
            tangent_V2=axial + around,
            abs_flux_W=absolute,
            signed_flux_W=signed,
        )
        if not np.isfinite(readings).all():
            raise ValueError("Nonfinite field diagnostic")
        for k, row in enumerate(rows):
            row.update({prefix + key: column[k] for key, column in values.items()})
    return rows


def main():
    rows = [row for name, model in cases().items() for row in predict(name, model)]
    writer = csv.DictWriter(sys.stdout, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)


if __name__ == "__main__":
    main()
