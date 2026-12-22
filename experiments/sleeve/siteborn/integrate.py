"""Integrate the paired air fields with the jacket absent from the field equations."""

from argparse import ArgumentParser
from itertools import combinations_with_replacement
from pathlib import Path
from unittest.mock import patch

import numpy as np
import torch

from experiments.assembly.records import complex_columns, save
from antsolve.solvers.joint import fields
from antsolve.solvers.joint.types import ETA, Currents

from ..born.measure import sample
from .solve import CASES, model, signature

# Gauss nodes per half panel and log radius, periodic azimuth samples.
RULES = {"low": (3, 3, 4), "high": (4, 4, 8)}


def restore(system, wall, folder):
    with np.load(folder / f"air-{int(wall)}.npz", allow_pickle=False) as data:
        if str(data["source"]) != signature(system):
            raise ValueError("air currents and site differ")
        shift = torch.zeros(3, dtype=torch.float64)
        wire = Currents(system._bodies[0], shift, torch.from_numpy(data["metal"]))
        z = data["z"].item()
        np.testing.assert_allclose((system._drives[0].T @ wire.j).item() * z, 1, rtol=1e-10)
        if wall:
            sheet = Currents(
                system._bodies[1],
                shift,
                torch.from_numpy(data["electric"]),
                torch.from_numpy(data["magnetic"]),
            )
            return z, (wire, sheet)
        return z, (wire,)


def sample_fields(system, currents, xyz, check):
    """Record direct fields in the call that also computes the reflected spectrum."""
    near = fields.near
    direct = {}

    def record(bodies, k, points):
        e, h = near(bodies[:1], k, points)
        direct["metal"] = e.numpy()
        if len(bodies) == 1:
            return e, h
        wall_e, wall_h = near(bodies[1:], k, points)
        direct["wall"] = wall_e.numpy()
        return e + wall_e, h + wall_h

    with patch.object(fields, "near", record):
        total = system._earth.near(currents, system._k, xyz)[0].numpy()
    if check:
        # Preserve all three coordinate bounds so both calls use the same ray grid.
        extrema = np.unique([xyz.argmin(0), xyz.argmax(0)])
        oracle = system._earth.near(currents, system._k, xyz[extrema])[0].numpy()
        np.testing.assert_allclose(total[extrema], oracle, rtol=1e-10, atol=1e-10)
    direct["soil"] = total - sum(direct.values())
    return direct


def moments(components, weight, z, k):
    """Use both orders of every cross term in each quadratic form."""
    for first, second in combinations_with_replacement(components, 2):
        x, y = components[first], components[second]
        factor = 1 if first == second else 2
        w = (factor * k / ETA) * weight[:, None]
        dz = -1j * z**2 * np.sum(w * x * y)
        dp = 0.5 * np.sum(w * x.conj() * y).real
        yield first, second, dz, dp


def measure(system, grid, rule, wall, folder):
    z, currents = restore(system, wall, folder)
    tube = currents[0].surface
    points, dv, *_ = sample(tube, np.arange(tube.panels), *RULES[rule])
    xyz = points.reshape(-1, 3)
    # Keep the long horizontal arms out of the low-altitude probe box. The
    # ground sampler uses the box to set its evanescent angular resolution.
    top = xyz[:, 2] >= 14.9
    totals = {}
    for mask in (top, ~top):
        print(grid, rule, int(wall), mask.sum(), "points", flush=True)
        fields = sample_fields(system, currents, xyz[mask], check=rule == "low")
        for a, b, dz, dp in moments(fields, dv.ravel()[mask], z, system._k):
            prev_z, prev_p = totals.get((a, b), (0j, 0.0))
            totals[a, b] = (prev_z + dz, prev_p + dp)
    for (a, b), (dz, dp) in totals.items():
        yield dict(
            grid=grid,
            rule=rule,
            wall=int(wall),
            first=a,
            second=b,
            **complex_columns("Z", z),
            **complex_columns("dZ", dz),
            dP_W=float(dp),
        )


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("grid", choices=CASES)
    cli.add_argument("rule", choices=RULES)
    cli.add_argument("--currents", required=True, type=Path)
    cli.add_argument("--output", required=True, type=Path)
    args = cli.parse_args()
    torch.set_num_threads(1)
    system = model(args.grid)
    rows = []
    for wall in CASES[args.grid]:
        site = system if wall else system.without_solid()
        rows.extend(measure(site, args.grid, args.rule, wall, args.currents))
        save(args.output, rows)
