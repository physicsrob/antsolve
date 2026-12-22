"""Exercise every request in the registered free-field programs with the default solver."""

import argparse
import csv
from contextlib import nullcontext
from hashlib import sha256
from math import ceil, pi
from pathlib import Path
import sys
import warnings
from unittest.mock import patch

import numpy as np
import torch

import antsolve
from compatibility.acceptance.check import PUBLIC, read
from compatibility.validation.mesh.evaluate import sphere
from antsolve.kernels import NEC2 as constants
from antsolve.solvers import deck


def programs(cache):
    for panel, (directory, selection) in PUBLIC.items():
        inputs = cache / directory / "stage" / "inputs"
        for model in read(selection / "selection.json")["models"]:
            identity = model["id"]
            yield panel, identity, inputs / identity / "free/input.nec", model["free"][
                "input_sha256"
            ]


def require(condition, what):
    if not condition:
        raise ValueError(what)


def check(event, result, previous):
    require(isinstance(result, antsolve.Result) and result.execution is event, "wrong action")
    require((result.solver, result.subdivisions) == ("default", 1), "wrong method")
    s = result.solution
    m = event.model
    require(event.new_solution or s is previous, "lost solution reuse")
    for values, shape in (
        (s.currents, (m.n,)),
        (s.charge, (m.n,)),
        (s.patch_currents, (len(m.patches), 3)),
        (result.impedances, (len(m.sources),)),
    ):
        require(
            np.shape(values) == shape and np.isfinite(values).all(), "invalid currents or feeds"
        )
    require(
        np.isfinite([s.accepted, s.loss, s.network_loss, s.radiated, s.kcl_error]).all(),
        "invalid power or network balance",
    )
    points = 0
    for grid, obs in zip(event.requests, result.observations, strict=True):
        far = grid.kind == "RP" and grid.mode != 1
        expected = np.fromiter(grid.samples(), dtype=(np.float64, 2 if far else 3))
        require(obs.grid == grid and np.array_equal(expected, obs.points), "wrong coordinates")
        require(
            obs.values.shape == expected.shape and np.isfinite(obs.values).all(), "invalid fields"
        )
        if far:
            require(
                obs.pattern is not None
                and obs.pattern.total_db.shape == (len(expected),)
                and np.isfinite(obs.pattern.total_db).all(),
                "invalid gain",
            )
        points += len(expected)
    return points


def field_power(response, n, above):
    """Gauss in cos(theta) and uniform azimuth. Even n splits a PEC image exactly in half."""
    theta, phi, weights = sphere(n)
    if above:
        # leggauss returns ascending cos(theta). Keep the upper hemisphere.
        theta, phi, weights = (x[-n * n :] for x in (theta, phi, weights))
    chunk = max(1, 131072 // max(1, len(response.segment_currents_a)))
    watts = 0.0
    for start in range(0, len(theta), chunk):
        rows = slice(start, start + chunk)
        et, ep = response.far_field(torch.from_numpy(theta[rows]), torch.from_numpy(phi[rows]))
        watts += (torch.from_numpy(weights[rows]) @ (et.abs().square() + ep.abs().square())).item()
    return watts / (2 * constants.eta)


def balance(response, model, expected):
    # Use the span of the whole source including the PEC image. The order
    # grows with electrical diameter. Check by actually doubling both axes.
    xyz = np.array([(w.a, w.b) for w in model.wires]).reshape(-1, 3)
    span = np.ptp(xyz, axis=0)
    above = model.ground == 1
    if above:
        span[2] = 2 * xyz[:, 2].max()
    size = np.linalg.norm(span) / constants.wavelength(model.f)
    n = max(16, 2 * ceil(5 + pi * size / 2))
    low, high = (field_power(response, m, above) for m in (n, 2 * n))
    return n, format(low / expected - 1, ".10g"), format(high / expected - 1, ".10g")


def geometry(model):
    """Area vector of the original patches, divided by their total area."""
    patches = model.patches
    residual = ""
    if patches:
        area = np.array([p.area for p in patches])
        normal = np.array([p.normal for p in patches])
        residual = format(np.linalg.norm(area @ normal) / area.sum(), ".10g")
    return model.ground, len(patches), residual


def evaluate(panel, identity, path, digest, *, power=False, progress=False):
    data = path.read_bytes()
    require(sha256(data).hexdigest() == digest, "archive content changed")
    return run(panel, identity, antsolve.parse_program(data), power=power, progress=progress)


def run(panel, identity, program, *, power=False, progress=False):
    previous = None
    completed = points = nonpositive = 0
    status = "ok"
    reading = ("", "", "")
    original = deck._solution

    def observe(response, action, *args):
        # Observe the actual driven currents before the backend discards
        # them. Do not add a card, change the drive or alter the returned data.
        nonlocal reading
        solution = original(response, action, *args)
        if action is program.executions[0] and action.model.ground in (-1, 1) and solution.radiated:
            reading = balance(response, action.model, solution.radiated)
        return solution

    monitor = patch.object(deck, "_solution", observe) if power else nullcontext()
    with warnings.catch_warnings(record=True) as caught, monitor:
        warnings.simplefilter("always", antsolve.AccuracyWarning)
        try:
            for event, result in zip(program.executions, antsolve.execute(program), strict=True):
                points += check(event, result, previous)
                previous = result.solution
                completed += 1
                nonpositive += previous.accepted <= 0 or previous.radiated <= 0
                if progress and (completed == 1 or completed % 10 == 0):
                    print(
                        identity,
                        completed,
                        len(program.executions),
                        reading,
                        file=sys.stderr,
                        flush=True,
                    )
        except (ValueError, ArithmeticError, RuntimeError, antsolve.DeckError) as error:
            print(panel, identity, completed, str(error), file=sys.stderr, flush=True)
            status = type(error).__name__
    alerts = {w.category.__name__ for w in caught}
    return (
        panel,
        identity,
        len(program.executions),
        completed,
        points,
        nonpositive,
        "+".join(sorted(alerts)),
        status,
        *reading,
        *geometry(program.executions[0].model),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument(
        "--power", action="store_true", help="integrate the first free-space or PEC pattern"
    )
    parser.add_argument("--progress", action="store_true")
    parser.add_argument("ids", nargs="*")
    args = parser.parse_args()
    cases = {item[1]: item for item in programs(args.cache)}
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        [
            "panel",
            "id",
            "actions",
            "completed",
            "points",
            "nonpositive",
            "warnings",
            "status",
            "order",
            "power_error",
            "refined_error",
            "first_ground",
            "patches",
            "area_residual",
        ]
    )
    ok = True
    for identity in args.ids or cases:
        if args.progress:
            print("start", identity, file=sys.stderr, flush=True)
        row = evaluate(*cases[identity], power=args.power, progress=args.progress)
        writer.writerow(row)
        sys.stdout.flush()
        ok &= row[7] == "ok"
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
