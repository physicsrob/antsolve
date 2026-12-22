"""Check the air-power bound on the drives in the public finite-soil models."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from dataclasses import replace
from hashlib import sha256
import math
import multiprocessing
from pathlib import Path
import sys
from unittest.mock import patch
import warnings

import numpy as np
import torch

import antsolve
from antsolve.kernels import NEC2 as constants
from antsolve.solvers import deck

from ..default.programs import programs


def _integrate(response, order, mode, cliff):
    """Sample only 0 <= cos(theta) <= 1, with a full azimuth at each latitude."""
    u, weights = np.polynomial.legendre.leggauss(order)
    theta = torch.from_numpy(np.arccos((u + 1) / 2)).repeat_interleave(2 * order)
    phi = (torch.arange(2 * order, dtype=torch.float64) * (math.pi / order)).repeat(order)
    step = max(1, 131072 // max(1, len(response.segment_currents_a)))
    powers = []
    for t, p in zip(theta.split(step), phi.split(step), strict=True):
        et, ep = response.far_field(t, p, mode=mode, cliff=cliff)
        powers.append(et.abs().square() + ep.abs().square())
    intensity = torch.cat(powers).view(order, 2 * order).mean(1) / (2 * constants.eta)
    return math.pi * (intensity.numpy() @ weights).item()


def load(case):
    _, name, path, digest = case
    data = path.read_bytes()
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"archive changed for {name}")
    return antsolve.parse_program(data)


@torch.no_grad()
def measure(item):
    case, index = item
    panel, name, _, _ = case
    program = load(case)
    event = program.executions[index]
    # Each distinct drive here has a fresh matrix and no dependency on
    # a previous solution. A restart would need the full program.
    if not event.matrix_setup or event.green or event.coupling:
        raise ValueError(f"dependent action in {name}")
    if index:
        program = replace(program, executions=(event,))
    m = event.model
    if m.ground not in (0, 2) or not m.sources or m.patches:
        raise ValueError(f"expected a driven wire over finite soil for {name}")
    # Preserve the requested screen and cliff. If the action has no far
    # field request, use the ordinary RP 0 projection of the same drive.
    request = next((g for g in event.requests if g.kind == "RP" and g.mode != 1), None)
    mode, cliff = (request.mode, request.cliff) if request else (0, None)
    points = np.array([(w.a, w.b) for w in m.wires]).reshape(-1, 3)
    extent = np.ptp(points, axis=0)
    extent[2] = 2 * points[:, 2].max()
    size = np.linalg.norm(extent) / constants.wavelength(m.f)
    order = max(24, math.ceil(10 + math.pi * size))
    original = deck._solution
    values = []

    def observe(response, action, *args):
        solution = original(response, action, *args)
        if action is not event:
            raise AssertionError(name)
        values.extend(_integrate(response, n, mode, cliff) for n in (order, 2 * order))
        return solution

    with warnings.catch_warnings(record=True) as notes, patch.object(deck, "_solution", observe):
        warnings.simplefilter("always", antsolve.AccuracyWarning)
        first = next(antsolve.execute(program))
    low, high = values
    s = first.solution
    available = s.accepted - s.loss - s.network_loss
    if available <= 0 or min(low, high) < 0 or not all(map(math.isfinite, (available, low, high))):
        raise ArithmeticError(name)
    return dict(
        panel=panel,
        id=name,
        gn=m.ground,
        mhz=m.f,
        screen=int(m.screen is not None),
        rp=mode if request else "added 0",
        order=order,
        available_w=f"{available:.10g}",
        upward_w=f"{high:.10g}",
        fraction=f"{low/available:.10g}",
        refined_fraction=f"{high/available:.10g}",
        warnings="+".join(sorted({w.category.__name__ for w in notes})),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--sample", choices=("first", "later", "all"), default="all")
    parser.add_argument("ids", nargs="*")
    args = parser.parse_args()
    reference = Path(__file__).resolve().parents[1] / "default/evidence/programs.csv"
    with reference.open() as stream:
        names = [r["id"] for r in csv.DictReader(stream) if r["first_ground"] in ("0", "2")]
    cases = {c[1]: c for c in programs(args.cache) if c[1] in names}
    if len(names) != 41 or set(cases) != set(names):
        raise ValueError("unexpected program selection")
    selected = []
    for name in args.ids or names:
        case = cases[name]
        for i, e in enumerate(load(case).executions):
            if e.new_solution and args.sample in ("all", "later" if i else "first"):
                selected.append((case, i))
    writer = None
    with ProcessPoolExecutor(
        max_workers=args.jobs, mp_context=multiprocessing.get_context("spawn")
    ) as pool:
        for row in pool.map(measure, selected):
            if writer is None:
                writer = csv.DictWriter(sys.stdout, fieldnames=list(row), lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            sys.stdout.flush()


if __name__ == "__main__":
    main()
