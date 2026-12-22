"""Run the registered controls and the documented supplementary cut study."""

import argparse
import csv
from dataclasses import dataclass
from math import isfinite, pi
from multiprocessing import get_context
import sys

import torch

from antsolve.kernels import Plan

from . import cylinder, observe, rooftop, sinusoidal
from .meshes import F0, cases, graded


@dataclass(frozen=True)
class Result:
    matrix: torch.Tensor
    rhs: torch.Tensor
    coeff: torch.Tensor
    currents: dict


def solve(plan, g, method, *, fine=False):
    """Common container only. Each calculation assembles its own equations."""
    if method == "legacy":
        matrix, rhs, coeff, abc = plan.solve(g)
        return Result(matrix, rhs, coeff, dict(abc=abc))
    if method == "zero_tube":
        from .rims import solve_dipole

        y = solve_dipole(plan, g, order=24 if fine else 16)
        return Result(y.matrix, y.rhs, y.coeff, dict(abc=y.abc, tube=True))
    if method in ("center", "galerkin"):
        orders = dict(order=18, source_order=12) if fine else {}
        y = sinusoidal.solve(plan, g, testing=method, **orders)
        return Result(y.matrix, y.rhs, y.coeff, dict(abc=y.abc))
    if method == "linear":
        y = rooftop.solve(plan, g, order=18 if fine else 12)
    elif method in ("tube", "reduced"):
        y = cylinder.solve(plan, g, kernel=method, order=24 if fine else 16)
    else:
        raise ValueError(f"unknown method {method}")
    current = torch.vdot(plan.voltage, y.endpoints.mean(-1))
    torch.testing.assert_close(current, y.feed_current, rtol=1e-10, atol=1e-14)
    return Result(y.matrix, y.rhs, y.coeff, dict(endpoints=y.endpoints, tube=method == "tube"))


def methods(sample, *, include_rims=False):
    if include_rims and sample.case == "graded":
        return ("linear", "tube", "zero_tube")
    if sample.case in {"graded", "pair"}:
        return ("linear", "tube")
    return ("legacy", "center", "galerkin", "linear") + (("tube",) if sample.straight else ())


def identify(sample, method):
    return dict(
        zip(("case", "hz", "count", "parts", "move", "method"), (*sample.key, method), strict=True)
    )


def observables(sample, plan, g, method, fine=False):
    y = solve(plan, g, method, fine=fine)
    phi90 = 0 if sample.case in {"dipole", "half", "graded"} else pi / 2
    read = observe.metrics(plan, g, **y.currents, phi90=phi90)
    residual = (y.matrix @ y.coeff - y.rhs).norm() / y.rhs.norm()
    info = dict(
        segments=plan.n,
        unknowns=len(y.coeff),
        width_m=(g.length[plan.feeds].sum() * g.wavelength).item(),
        min_length_radius=(g.length / g.radius).min().item(),
        solve_rel=residual.item(),
        asymmetry=((y.matrix - y.matrix.T).norm() / y.matrix.norm()).item(),
        condition=torch.linalg.cond(y.matrix).item(),
    )
    if not all(map(isfinite, (*info.values(), *read.values()))):
        raise ArithmeticError((sample.key, method, info, read))
    return {**identify(sample, method), **info, **read}


def selected(sample):
    """Cases to repeat with higher quadrature orders."""
    c, hz, n, p, move = sample.key
    if c == "dipole":
        return (hz, n, p, move) in {
            (F0, 24, 3, "uniform"),
            (F0, 24, 3, "drive"),
            (F0, 24, 3, "tip"),
            (F0, 24, 32, "uniform"),
            (F0, 37, 3, "uniform"),
            (550_000_000, 24, 3, "uniform"),
            (600_000_000, 128, 12, "uniform"),
        }
    if c.startswith("feeder"):
        return (n, move) in {(1, "uniform"), (2, "both"), (8, "arms")}
    if c == "pair":
        return n in (40, 128)
    if c == "graded":
        return hz == F0 and n == 64
    return (n, p) in {(1, 1), (4, 1), (4, 4)}


@torch.no_grad()
def _rows(item):
    sample, check = item
    plan = Plan(sample.model)
    g = plan.geometry()
    order = list(methods(sample))
    if check:
        if "legacy" in order:
            order.remove("legacy")
        if sample.straight:
            order.append("reduced")
    return [observables(sample, plan, g, method, fine=check) for method in order]


def write(rows, out=sys.stdout):
    writer = None
    for row in rows:
        if writer is None:
            writer = csv.DictWriter(out, fieldnames=list(row), lineterminator="\n")
            writer.writeheader()
        writer.writerow({k: f"{v:.13g}" if isinstance(v, float) else v for k, v in row.items()})


def _stream(work):
    for group in work:
        yield from group


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--study", choices=("primary", "graded", "quadrature"), default="primary")
    args = parser.parse_args()
    torch.set_num_threads(1)
    if args.study == "primary":
        work = [(s, False) for s in cases()]
    elif args.study == "graded":
        work = [(s, False) for s in graded()]
    else:
        work = [(s, True) for s in (*cases(), *graded()) if selected(s)]
    if args.jobs == 1:
        write(_stream(map(_rows, work)))
    else:
        with get_context("spawn").Pool(args.jobs) as pool:
            write(_stream(pool.imap(_rows, work)))


if __name__ == "__main__":
    main()
