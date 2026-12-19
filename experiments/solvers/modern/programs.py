"""Exercise every request in the registered free-field programs with the default solver."""

import argparse
import csv
from hashlib import sha256
from pathlib import Path
import sys
import warnings

import numpy as np

import necneo
from compatibility.acceptance.check import PUBLIC, read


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
    require(isinstance(result, necneo.Result) and result.execution is event, "wrong action")
    require((result.solver, result.subdivisions) == ("modern", 1), "wrong method")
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


def evaluate(panel, identity, path, digest):
    data = path.read_bytes()
    require(sha256(data).hexdigest() == digest, "archive content changed")
    program = necneo.parse_program(data)
    previous = None
    completed = points = nonpositive = 0
    status = "ok"
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", necneo.AccuracyWarning)
        try:
            for event, result in zip(program.executions, necneo.execute(program), strict=True):
                points += check(event, result, previous)
                previous = result.solution
                completed += 1
                nonpositive += previous.accepted <= 0 or previous.radiated <= 0
        except (ValueError, ArithmeticError, RuntimeError, necneo.DeckError) as error:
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
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("ids", nargs="*")
    args = parser.parse_args()
    cases = {item[1]: item for item in programs(args.cache)}
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        ["panel", "id", "actions", "completed", "points", "nonpositive", "warnings", "status"]
    )
    ok = True
    for identity in args.ids or cases:
        row = evaluate(*cases[identity])
        writer.writerow(row)
        sys.stdout.flush()
        ok &= row[-1] == "ok"
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
