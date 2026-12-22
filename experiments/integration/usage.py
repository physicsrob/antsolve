"""Count pair evaluations in a single-process forward run.

Use python -m experiments.integration.usage. The instrumentation is confined
to this script and measures calls after subdivision and symmetry reduction.
"""

import csv
import sys
from collections import Counter
from contextlib import contextmanager
from unittest.mock import patch

import torch

from examples import yagi_rejection as yagi
from antsolve.solvers.integrals import pairs

from . import quadrature
from .decks import programs
from .models import DOUBLETS, offset_pair, tilted_pair
from .study import Study


@contextmanager
def count():
    """Instrument this process during one forward evaluation."""
    counts = Counter()

    def direct(*args, order):
        counts[f"gauss_{order}"] += len(args[0])
        return quadrature.direct(*args, order=order)

    endpoint = pairs.parallel

    def parallel(*args):
        counts["parallel"] += len(args[0])
        return endpoint(*args)

    panels = quadrature._panels

    def graded(delta, u, v, S, T, radius):
        result = panels(delta, u, v, S, T, radius)
        same = (u == v).all(-1) | (u == -v).all(-1)
        for kind, mask in (("short", same), ("angled", ~same)):
            counts[kind] += int(mask.sum())
            counts[kind + "_panels"] += int(mask[result[0]].sum())
        return result

    with (
        patch.object(pairs, "parallel", parallel),
        patch.object(pairs, "direct", direct),
        patch.object(quadrature, "_panels", graded),
    ):
        yield counts


def cases():
    solver = Study()
    yield "offset", lambda: offset_pair(solver, torch.tensor(700.0, dtype=torch.float64))
    yield "tilted", lambda: tilted_pair(solver, torch.tensor(0.5, dtype=torch.float64))
    for name, model in DOUBLETS.items():
        yield name, lambda m=model: m.impedance(solver, m.start())
    yield "yagi", lambda: yagi.objective(
        torch.zeros(26, dtype=torch.float64), yagi.mesh(19), solver=solver
    )
    for case, _, _ in programs():
        yield case.name, lambda c=case: solver.simulate(c.data, dialect=c.dialect)


@torch.no_grad()
def main():
    columns = [f"gauss_{order}" for order, _, _ in pairs._RULES] + ["parallel", "short", "angled"]
    rows = csv.writer(sys.stdout, lineterminator="\n")
    rows.writerow(["case", "total", *columns, "short_panels", "angled_panels"])
    for name, run in cases():
        with count() as counts:
            run()
        values = [counts[k] for k in columns]
        if not sum(values):
            raise ArithmeticError(f"No wire interactions for {name}")
        rows.writerow([name, sum(values), *values, counts["short_panels"], counts["angled_panels"]])
        sys.stdout.flush()


if __name__ == "__main__":
    main()
