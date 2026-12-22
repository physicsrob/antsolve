"""Measure local incident work without using the assembled interaction matrices."""

from csv import DictWriter
import sys

import numpy as np

from antsolve import DefaultSolver
from antsolve.solvers.joint import Port, cube, fields, power, surface
from antsolve.solvers.joint.types import ETA

FREQUENCY = 55e6
CENTERS = ((-0.26, 0.04, 0.10), (0.29, -0.06, 0.02))
HALF = 0.21
WAVE = ((2 / 3, -1 / 3, 2 / 3), (1 + 2j, 2 + 4j, 0))
EPSILON = (2 - 0.2j, 3 - 0.1j)


def geometry():
    center = np.array([0.08, -0.06, -0.44])
    points = center + 0.14 * np.array([[-1, -1, 0], [1, -1, 0], [1, 1, 0], [-1, 1, 0]])
    plate = surface(points, [(0, 1, 2), (0, 2, 3)])
    port = Port(plate, np.array([[2.0, -1.0, 0.0], [2.0, -1.0, 0.0]]))
    return port, (cube(CENTERS[0], 0.22, 1), cube(CENTERS[1], 0.24, 1))


def sampled_currents(body, order):
    """Positions and signed J and M times differential area, on every face."""
    x, w = np.polynomial.legendre.leggauss(order)
    a, b = np.meshgrid((1 + x) / 2, (1 + x) / 2)
    nodes = np.stack((1 - a, (1 - b) * a, b * a), axis=-1).reshape(-1, 3)
    # Normalized area weights include the collapsed coordinate Jacobian.
    weights = (np.outer(w, w) * a / 2).ravel()
    xyz = body.surface.xyz
    points = nodes @ xyz
    labels = body.surface.mapping

    def weighted(current):
        if current is None:
            return np.zeros_like(points.reshape(-1, 3))
        signed = np.sign(labels) * current.numpy()[np.abs(labels) - 1]
        moment = np.einsum("ti,tqid->tqd", signed, points[:, :, None] - xyz[:, None])
        return (0.5 * moment * weights[None, :, None]).reshape(-1, 3)

    return points.reshape(-1, 3) + body.shift.numpy(), weighted(body.j), ETA * weighted(body.m)


def direct_work(body, others, k, wave=None, *, order=6):
    """Integrate Re(J*·E + M*·H)/2 using only independently evaluated fields."""
    points, j, m = sampled_currents(body, order)
    if others:
        e, h = (t.numpy() for t in fields.near(others, k, points))
    else:
        e = h = 0
    if wave:
        direction, p = map(np.asarray, wave)
        phase = np.exp(1j * k * (points @ direction))[:, None]
        e = e + phase * p
        h = h + phase * np.cross(p, direction) / ETA
    return (np.vdot(j, e).real + np.vdot(m, h).real) / 2


def measurements():
    port, solids = geometry()
    system = DefaultSolver().prepare_surfaces(
        port, frequency_hz=FREQUENCY, solids=solids, order=8, mutual_order=8
    )
    for case, wave, epsilon in (
        ("transmit", None, EPSILON),
        ("receive", WAVE, EPSILON),
        ("air", None, (EPSILON[0], 1.0)),
    ):
        solution = system.solve(epsilon_r=epsilon, incident=wave, voltage=0 if wave else 1)
        k, currents = solution.k, solution.currents
        supply = (
            sum(direct_work(c, (), k, wave) for c in currents)
            if wave
            else float(solution.accepted_power)
        )
        outgoing = float(solution.radiated_power(order=8))
        separate = [float(power.radiated((c,), k, order=8)) for c in currents]
        heat = solution.absorbed_powers(order=8)
        for i, (body, center) in enumerate(zip(currents[1:], CENTERS, strict=True), 1):
            plate, neighbour = currents[0], currents[3 - i]
            face = direct_work(body, (plate, neighbour), k, wave) - separate[i]
            yield dict(
                case=case,
                body="AB"[i - 1],
                heat_W=float(heat[i - 1]),
                face_W=face,
                flux10_W=float(solution.inward_flux(center, HALF, order=10)),
                flux18_W=float(solution.inward_flux(center, HALF, order=18)),
                no_neighbour_W=direct_work(body, (plate,), k, wave) - separate[i],
                no_wave_W=face - direct_work(body, (), k, wave) if wave else None,
                scattered_W=separate[i],
                supply_W=supply,
                coherent_W=outgoing,
                incoherent_W=sum(separate),
            )


if __name__ == "__main__":
    rows = list(measurements())
    out = DictWriter(sys.stdout, list(rows[0]), lineterminator="\n")
    out.writeheader()
    out.writerows(rows)
