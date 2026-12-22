"""Check the ordered interaction and first derivatives without solving an antenna."""

from argparse import ArgumentParser
import csv
from functools import partial
from math import pi
import sys

import numpy as np
import torch

from experiments.galerkin.sinusoidal import _response
from antsolve.kernels import Geometry
from antsolve.solvers import sinusoidal

from .derivatives import NAMES, audit
from .pairs import integrate
from .score_wire import score


def _real(array):
    return torch.as_tensor(np.array(array), dtype=torch.float64)


def _batch(cases):
    return tuple(_real([p[k] for p in cases]) for k in ("delta", "u", "v", "S", "T", "a"))


def evaluate(delta, u, v, S, T, a, w, *, rule=integrate):
    """Adapter for score_wire.py. Return one matrix and its source tilt derivative."""
    args = _batch([dict(delta=delta, u=u, v=v, S=S, T=T, a=a)])
    d, receiver, source, s, t, radius = args

    def tilted(angle):
        direction = source * angle.cos() + _real(w) * angle.sin()
        return rule(d, receiver, direction, s, t, radius)[0]

    pair = torch.func.jvp(tilted, (_real(0.0),), (_real(1.0),))
    return tuple(q.numpy() for q in pair)


def _geometry(delta, u, v, S, T, radius):
    """Map one dimensionless ordered pair into the solver's wavelength units."""
    assert len(S) == 1
    k = sinusoidal.K
    return Geometry(
        torch.cat((delta, torch.zeros_like(delta))) / k,
        torch.cat((u, v)),
        torch.cat((S, T)) * (2 / k),
        radius.repeat(2) / k,
        delta.new_tensor(1.0),
    )


def _tested(g, nodes, weights):
    field = _response(g, slice(0, 1), nodes, 8)[0, :, 1, :]
    test = sinusoidal._weighted_tests(nodes, weights)[0].to(field.dtype)
    return ((test.mT @ field) * (4 * pi / (1j * sinusoidal.NEC2.eta)))[None]


def direct_field(delta, u, v, S, T, radius, *, order=12):
    """Direct field control before reciprocal averaging."""
    g = _geometry(delta, u, v, S, T, radius)
    nodes, weights = sinusoidal._observation(g, order)
    return _tested(g, nodes[:1], weights[:1])


def moved(args, x):
    """Displace, rotate through the centers to first order, and resize each pair."""
    delta, u, v, S, T, a = args
    du = torch.linalg.cross(x[3:6].expand_as(u), u)
    dv = torch.linalg.cross(x[6:9].expand_as(v), v)
    return delta + x[:3], u + du, v + dv, S + x[9], T + x[10], a + x[11]


def jacobians(cases, rule=integrate):
    """All derivatives of a batch, in the same coordinates as the NumPy audit."""
    args = _batch(cases)

    def motion(x):
        m = rule(*moved(args, x))
        return torch.view_as_real(m), m

    jac, value = torch.func.jacfwd(motion, has_aux=True)(args[0].new_zeros(len(NAMES)))
    return value.numpy(), torch.view_as_complex(jac.movedim(-1, 1).contiguous()).numpy()


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--tilt", action="store_true", help="compare both methods with the frozen 12 cases"
    )
    rows = csv.writer(sys.stdout, lineterminator="\n")
    if parser.parse_args().tilt:
        rows.writerow(
            [
                "case",
                "method",
                "max_entry_error",
                "max_tilt_error",
                "scaled_error",
                "scaled_tilt_error",
            ]
        )
        for method, rule in [("field", direct_field), ("hybrid", integrate)]:
            for label, error, scaled in score(partial(evaluate, rule=rule)):
                rows.writerow([label, method, *error, *scaled])
        return
    rows.writerow(
        [
            "case",
            "max_entry_error",
            "max_derivative_error",
            "worst_scaled_axis",
            "max_scaled_derivative_error",
        ]
    )
    for row in audit(jacobians):
        rows.writerow(row)
        if not (row[1] < 2e-10 and row[4] < 1e-9):
            raise ArithmeticError(row)


if __name__ == "__main__":
    main()
