"""Integrate the bare doublet's field over a swept annulus at 7.1 MHz."""

from argparse import ArgumentParser
from math import log, pi
from pathlib import Path

import numpy as np
import torch

from examples.feeder_clearance import doublet
from experiments.assembly.records import complex_columns, save
from antsolve import DefaultSolver
from antsolve.solvers.joint import ring_current
from antsolve.solvers.joint.types import ETA

B = 0.0015
# Mesh (level, m, assembly order), then quadrature (per half panel, radial, angles).
CASES = {
    "coarse": ((1, 1, 8), (4, 3, 6)),
    "axial": ((2, 1, 10), (4, 3, 6)),
    "angular": ((2, 2, 10), (4, 3, 6)),
    "quadrature": ((2, 1, 10), (6, 4, 8)),
}


def gauss(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return (x + 1) / 2, w / 2


def regions(port):
    """Both halves related by a half turn and path reversal."""
    t = port.surface
    i = np.arange(t.panels // 2)
    np.testing.assert_allclose(t.length[i], t.length[::-1][i], atol=1e-14)
    bent = t.curvature[i].any(axis=1)
    bends = np.flatnonzero(bent)
    result = {
        "arms": i[i < bends[0]],
        "top": i[bent & (np.linalg.norm(t.curvature[i], axis=1) < 150)],
        "legs": i[(i > bends[0]) & ~bent & (i < bends[-1])],
        "bottom": i[bent & (np.linalg.norm(t.curvature[i], axis=1) > 150)],
        "drive": i[port.drive[i] > 0],
    }
    np.testing.assert_array_equal(np.concatenate(list(result.values())), i)
    np.testing.assert_allclose(
        [2 * t.length[v].sum() for v in result.values()],
        [19.98, pi * 0.010, 27.97, pi * 0.005, 0.040],
    )
    return result


def sample(t, i, ns, nr, nphi, *, outer=B):
    """Grade towards both cuts. Integrate in log radius and periodic azimuth."""
    x, w = gauss(ns)
    u = np.r_[0.5 * x**2, 1 - 0.5 * x**2]
    ds = t.length[i, None] * np.tile(x * w, 2)
    y, v = gauss(nr)
    length = log(outer / t.a)
    r = t.a * np.exp(length * y)
    phi = 2 * pi * np.arange(nphi) / nphi
    c, s = np.cos(phi), np.sin(phi)
    center, tangent, e, f = t.frame(i[:, None], u)
    normal = e[:, :, None] * c[:, None] + f[:, :, None] * s[:, None]
    points = center[:, :, None, None] + r[:, None, None] * normal[:, :, None]
    h = 1 - r[:, None] * (t.curvature[i] @ np.stack([c, s]))[:, None]
    dv = ds[:, :, None, None] * (length * r**2 * v)[:, None] * (2 * pi / nphi) * h[:, None]
    np.testing.assert_allclose(
        dv.sum((1, 2, 3)), pi * (outer**2 - t.a**2) * t.length[i], rtol=2e-7, atol=0
    )
    return points, dv, tangent[:, :, None, None], normal[:, :, None]


def fields(state, i, rule):
    t = state.currents[0].surface
    points, dv, tangent, normal = sample(t, i, *rule)
    electric = state.near_field(points.reshape(-1, 3))[0].numpy().reshape(points.shape)
    # The drive reverses under a rotation about z. Check one point from every panel.
    rotate = np.array([-1, -1, 1])
    opposite = state.near_field(points[:, 0, -1, 0] * rotate)[0].numpy()
    np.testing.assert_allclose(opposite, -electric[:, 0, -1, 0] * rotate, rtol=1e-6, atol=1e-6)
    axes = normal, np.cross(tangent, normal), tangent
    for name, axis in zip(("radial", "hoop", "axial"), axes, strict=True):
        e = np.sum(electric * axis, axis=-1)
        yield name, np.sum(dv * e**2), np.sum(dv * abs(e) ** 2)


def local(state, i):
    """Cylindrical line-charge approximation using the net axial current."""
    body = state.currents[0]
    t = body.surface
    left, mid, right = (ring_current(body, i, u).numpy() for u in (0, 0.5, 1))
    slope = right - left
    bubble = mid - 0.5 * (left + right)
    w = log(B / t.a) * (ETA / state.k) ** 2 / (2 * pi * t.length[i])
    for square in (np.square, lambda x: abs(x) ** 2):
        yield np.sum(w * (square(slope) + 16 * square(bubble) / 3))


def measure(case):
    (level, m, order), rule = CASES[case]
    port = doublet(level, m=m)
    state = DefaultSolver().solve_surfaces(port, frequency_hz=7.1e6, order=order)
    print(case, state.impedance.item(), flush=True)
    for region, i in regions(port).items():
        terms = list(fields(state, i, rule))
        direct, norm = local(state, i)
        terms.append(("line", -direct, norm))
        for component, reaction, energy in terms:
            # Multiply each integral by two for the other half of the path.
            dz = -2j * state.k / ETA * reaction / state.current.item() ** 2
            heat = state.k / ETA * energy
            yield dict(
                case=case,
                region=region,
                component=component,
                **complex_columns("Z", state.impedance.item()),
                **complex_columns("dZ", dz),
                dP_W=float(heat),
            )
        print(region, flush=True)


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("cases", nargs="+", choices=CASES)
    cli.add_argument("--output", type=Path, required=True)
    args = cli.parse_args()
    torch.set_num_threads(1)
    rows = []
    for name in args.cases:
        rows.extend(measure(name))
        save(args.output, rows)
