"""Compare all nine entries and twelve first derivatives, before assembly."""

from argparse import ArgumentParser
import csv
from functools import partial
import sys
from typing import NamedTuple

import numpy as np
import torch

from necneo.solvers import sinusoidal as ss

from .line_data import AXES, LIMIT, suites
from .lines import line
from .pairs import integrate
from .quadrature import _panels
from .validate import _geometry, _tested, installed, jacobians

FORMS = ("source", "corners", "regular", "weak", "edges")
CANDIDATES = ("regular", "weak", "edges", "edges-12")


class Error(NamedTuple):
    pair: str | int
    value_abs: float
    derivative_abs: float
    scaled: float
    misses: int
    worst_axis: str
    row: int
    column: int
    near_zero_count: int
    near_zero_abs: float


def _graded(delta, u, v, S, T, radius, *, order):
    """Use the installed line field and change only receiver panels."""
    args = delta, u, v, S, T, radius
    _, mid, half = _panels(*(x.detach() for x in args))
    nodes, w = ss._rule(order, S.device)
    s = (mid[:, None] + half[:, None] * nodes).reshape(1, -1) * (S / ss.K)
    ds = (half[:, None] * w).reshape(1, -1) * (S / ss.K)
    return _tested(_geometry(*args), s, ds)


def _single(fn, *args):
    return torch.cat([fn(*(v[i : i + 1] for v in args)) for i in range(len(args[0]))])


def rule(name, *, order=14, endpoints=True, analytic=True):
    if name.endswith("-12"):
        name, order = name.removesuffix("-12"), 12
    if name == "hybrid":
        return partial(integrate, endpoints=endpoints)
    if name in ("installed", "graded-field"):
        field = installed if name == "installed" else _graded
        return partial(_single, partial(field, order=order))
    if name not in FORMS:
        raise ValueError(f"unknown interaction rule {name!r}")
    near = partial(line, form=name, order=order, analytic=analytic)
    return partial(integrate, near=near, endpoints=endpoints)


def compare(inputs, ref, fn):
    m, d = jacobians(list(inputs.values()), fn)
    pred = np.concatenate((m[:, None], d), axis=1)
    if ref.shape != pred.shape or not (np.isfinite(pred).all() and np.isfinite(ref).all()):
        raise ArithmeticError("nonfinite output or shape mismatch")
    err = np.abs(pred - ref)
    scaled = err / (1 + np.abs(ref))
    for name, raw, e, target in zip(inputs, err, scaled, ref, strict=True):
        k, i, j = np.unravel_index(e.argmax(), e.shape)
        tiny = np.abs(target) < 1e-8
        yield Error(
            name,
            float(raw[0].max()),
            float(raw[1:].max()),
            float(e.max()),
            int((e > LIMIT).sum()),
            AXES[k],
            int(i),
            int(j),
            int(tiny.sum()),
            float(raw[tiny].max(initial=0)),
        )


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--orders", action="store_true", help="sweep orders without the parallel shortcut"
    )
    args = parser.parse_args()
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(["suite", "method", "order", "parallel_shortcut", *Error._fields])
    for suite, (inputs, ref) in suites():
        settings = (
            [(name, n, False) for n in (10, 12, 14, 16, 18) for name in FORMS]
            if args.orders
            else [
                ("installed", 12, False),
                ("graded-field", 12, False),
                ("hybrid", 14, True),
                *((name, 14, True) for name in FORMS),
                ("edges", 12, True),
            ]
        )
        for name, n, aligned in settings:
            fn = rule(name, order=n, endpoints=aligned)
            rows = list(compare(inputs, ref, fn))
            for row in rows:
                out.writerow([suite, name, n, int(aligned), *row])
            sys.stdout.flush()
            trial = (name in ("regular", "weak", "edges") and n == 14) or (
                name == "edges" and n == 12
            )
            if trial and any(r.misses for r in rows):
                raise ArithmeticError((suite, name, max(rows, key=lambda r: r.scaled)))


if __name__ == "__main__":
    main()
