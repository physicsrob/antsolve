"""Compare direct and projected fields with currents held fixed."""

from argparse import ArgumentParser
from math import pi
from pathlib import Path

import numpy as np
import torch

from experiments.assembly.records import cache, save
from antsolve.solvers.joint import _sky, fields, round_fields
from antsolve.solvers.joint.types import ETA, Currents

from ..extension import recover
from .sources import problem, samples, solve

GAPS = np.array([0.5, 1, 2, 5, 10, 20, 40])


def observations(name, b):
    """The first group contains far directions. The others are exterior points."""
    if name == "site":
        angle, elev = np.meshgrid(np.arange(8) * pi / 4, np.array([15, 45, 75]) * pi / 180)
        yield (
            "far",
            np.stack(
                (np.cos(angle) * np.cos(elev), np.sin(angle) * np.cos(elev), np.sin(elev)), axis=-1
            ).reshape(-1, 3),
        )
        yield "wall", np.array([[x, 0.226, z] for z in (1.3, 2.5, 3.7) for x in (-0.4, 0, 0.4)])
    else:
        elev = np.array([0, 30, 60, 75]) * pi / 180
        yield "far", np.column_stack((np.cos(elev), 0 * elev, np.sin(elev)))
    radius = b * (1 + GAPS)
    if name == "site":
        yield "leg", np.array([0, 0.025, 2.5]) + radius[:, None] * [0, 1, 0]
        yield (
            "bend",
            np.array([0, 0.020, 1.005]) + ((radius + 0.005) / np.sqrt(2))[:, None] * [0, 1, -1],
        )
        yield "tip", np.array([10, 0.025, 15]) + radius[:, None] * [0, 1, 0]
    else:
        for label, z in (("drive", 0.001), ("arm", 0.05), ("tip", 0.1016)):
            yield label, np.array([0, 0, z]) + radius[:, None] * [1, 0, 0]


def volume(k, quadrature, rays, far):
    """Apply the outgoing electric dyadic directly to the polarization."""
    e = np.zeros(rays.shape, complex)
    h = np.zeros_like(e)
    moment = np.zeros(3, complex)
    norm = 0.0
    for xyz, p, energy in quadrature:
        moment += p.sum(axis=0)
        norm += energy
        if far:
            e += np.exp(1j * k * (rays @ xyz.T)) @ p
            continue
        for point, electric, magnetic in zip(rays, e, h, strict=True):
            r = point - xyz
            rr = np.einsum("ij,ij->i", r, r)
            dist = np.sqrt(rr)
            green = np.exp(-1j * k * dist) / (4 * pi * dist)
            grad = -(1 + 1j * k * dist) * green / rr
            dot = np.einsum("ij,ij->i", r, p) / rr
            electric += (k * k * green + grad) @ p - ((k * k * green + 3 * grad) * dot) @ r
            curl = r.T @ (grad[:, None] * p)
            magnetic += (curl - curl.T)[[1, 2, 0], [2, 0, 1]]
    if far:
        e = k * k / (4 * pi) * (e - rays * (rays * e).sum(axis=1, keepdims=True))
    return (-1j * ETA * e, k * h), norm, k * moment


def measure(name, system, layer, source, orders=(9, 13), *, stations=None):
    tube, k, b = system._metal[0], system._k, layer.outer_radius
    local = recover(tube, b, source["p"], order=system._order)
    factor = -0.5 * ETA * k * layer.epsilon_r.imag / abs(layer.epsilon_r - 1) ** 2
    projected = torch.from_numpy(source["h"] - source["j"])
    expected = sum(v.sum(0) for _, v in round_fields.radiation(tube, k, projected)).numpy()
    if stations is None:
        stations = observations(name, b)
    for station, rays in stations:
        far = station == "far"
        sky = far and system._earth is not None
        obs = np.vstack((rays, rays * [1, 1, -1])) if sky else rays

        def metal(j):
            bodies = (Currents(tube, torch.zeros(3, dtype=torch.float64), torch.from_numpy(j)),)
            if sky:
                return (_sky.far(bodies, k, system._earth.eps, rays).numpy(),)
            if far:
                return (fields.far(bodies, k, rays).numpy(),)
            return tuple(value.numpy() for value in fields.near(bodies, k, rays))

        bare, equivalent = metal(source["j"]), metal(source["h"])
        direct = []
        for order in orders:
            quad = samples(tube, b, local, [] if far else rays, order)
            value, norm, moment = volume(k, quad, obs, far)
            if sky:
                up, down = torch.from_numpy(value[0]).chunk(2)
                reflected = _sky._reflected(torch.from_numpy(rays), down, system._earth.eps)
                value = ((up + reflected).numpy(),)
            np.testing.assert_allclose(factor * norm, source["heat"], rtol=5e-8, atol=0)
            np.testing.assert_allclose(moment, expected, rtol=1e-8, atol=1e-15)
            direct.append(value)
        for field in range(len(bare)):
            total = bare[field] + direct[-1][field]
            scale = np.linalg.norm(total, axis=1)
            delta = np.linalg.norm(equivalent[field] - total, axis=1)
            change = np.linalg.norm(direct[0][field] - direct[-1][field], axis=1)
            if not np.isfinite(scale + delta + change).all() or min(scale) <= 0:
                raise ArithmeticError("nonfinite or unresolved sample")
            print(
                name,
                station,
                "EH"[field],
                "max",
                max(delta / scale),
                "quad",
                max(change / scale),
                flush=True,
            )
            for i, (x, y, z) in enumerate(rays):
                yield dict(
                    case=name,
                    station=station,
                    field="EH"[field],
                    gap_over_b="" if station in ("wall", "far") else GAPS[i],
                    x=x,
                    y=y,
                    z=z,
                    magnitude=scale[i],
                    jacket=np.linalg.norm(direct[-1][field][i]),
                    delta=delta[i],
                    relative=delta[i] / scale[i],
                    quadrature=change[i] / scale[i],
                )


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--cache", type=Path)
    cli.add_argument("--out", type=Path, default=Path(__file__).with_name("results.csv"))
    args = cli.parse_args()
    rows = []
    with cache(args.cache):
        for name in ("site", "wide"):
            system, layer, wall = problem(name)
            source = solve(system, layer, wall)
            rows.extend(measure(name, system, layer, source))
    save(args.out, rows)


if __name__ == "__main__":
    main()
