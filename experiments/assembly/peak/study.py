"""Compare an order-five finite-element interior and the boundary integral interior."""

import argparse
from contextlib import contextmanager
from csv import DictWriter
from dataclasses import replace
import sys
from unittest.mock import patch

import numpy as np
from scipy.special import roots_legendre

from ...physics.cube.reference import _ring, _spectral_rule
from ...physics.ilic.wire import arm_transform, geometry, point_matrix
from ...physics.peak import model, radiation
from ...physics.peak.study import problem
from ...physics.peak.surface import mesh
from .interior import Interior

PEAK = (25, 26, 27)
MARKERS = tuple(range(10, 60))
ANCHORS = (14, 19, *PEAK, 40)
DEGREE = 6
GRIDS = {"graded": (3, 4, 3), "fine": (3, 5, 4), "deep": (5, 4, 3)}


@contextmanager
def at_frequency(mhz):
    """Keep the previous single-frequency study unmodified. Run serially."""
    wire = geometry(mhz)
    with (
        patch.multiple(model, WIRE=wire, K=wire.k),
        patch.multiple(radiation, WIRE=wire, K=wire.k),
    ):
        yield wire


def reduced(wire, cutoff=32768):
    """Thin-wire alternative. Sample one radius from a line rather than averaging rings."""
    kappa = wire.k * wire.half_length_m
    rho = wire.radius_m / wire.half_length_m
    q, w = _spectral_rule(kappa, cutoff, 12)
    g, _ = _ring(kappa, 0, np.array([rho]), q)
    f = arm_transform(q, DEGREE)
    # This evanescent kernel decays exponentially. No algebraic tail.
    weighted = w * g[0] * (kappa**2 - q**2)
    return (1j * model.ETA / (np.pi * kappa)) * (f.T @ (weighted[:, None] * f))


def drive(wire, width=0.0):
    """Mean of each axial basis function over the central voltage span."""
    if width == 0:
        return (-1.0) ** np.arange(DEGREE)
    t, w = roots_legendre(DEGREE)
    u = (t + 1) * width / (4 * wire.half_length_m)
    v = np.polynomial.legendre.legvander(2 * u - 1, DEGREE - 1)
    return (0.5 * w * (1 - u)) @ v


def configuration(case):
    if case in GRIDS:
        return model.Problem(mesh(*GRIDS[case]), p=3), 4
    if case in ("fem4", "fem6"):
        return problem("uniform"), int(case[-1])
    return problem(case), 5


def kernel(p, wire, distance):
    """Offset the cube rigidly in x. The free-space boundary matrices are unchanged."""
    x, y, z = p.axes
    shifted = replace(p, axes=(x + (distance - 0.010), y, z))
    with patch.object(model, "WIRE", wire):
        return shifted.rhs


def solve(p, response, rhs, wire_matrix, v, *, radiation_check):
    # Keep every interaction bilinear until accepting power at the port.
    left = rhs.T.copy()
    left[:, : p.j.n] *= -1
    reaction = 4 * left @ response
    reciprocity = np.linalg.norm(reaction - reaction.T) / np.linalg.norm(reaction)
    bare = v @ np.linalg.solve(wire_matrix, v)
    i = np.linalg.solve(wire_matrix + reaction, v)
    y = v @ i
    imbalance = None
    if radiation_check:
        out = radiation.power(p, dict(q=response @ i, current=i), order=24)
        imbalance = 2 * out / y.real - 1
    return dict(
        bare_r=(1 / bare).real,
        bare_x=(1 / bare).imag,
        r=(1 / y).real,
        x=(1 / y).imag,
        dg_us=1e6 * (y - bare).real,
        db_us=1e6 * (y - bare).imag,
        imbalance=imbalance,
        reciprocity=reciprocity,
    )


def run(index, cases, *, controls=False, boundary=False, field=None):
    mhz = 10 + index * 590 / 60
    with at_frequency(mhz) as wire:
        v = drive(wire)
        exact = point_matrix(wire, DEGREE, 32768)
        line = reduced(wire) if controls else None
        for case in cases:
            p, degree = configuration(case)
            outside = p.medium(1.0)
            grid = p.axes if field is None else configuration(field)[0].axes
            fem = Interior(p, degree, field_axes=grid)
            variants = [("ring", p.rhs, exact, v)]
            if controls and case == "uniform":
                variants.extend(
                    (
                        ("reduced", p.rhs, line, v),
                        ("line", kernel(p, replace(wire, radius_m=0), 0.010), line, v),
                        ("span", p.rhs, exact, drive(wire, 0.010)),
                        ("clearance", kernel(p, wire, 0.0105), exact, v),
                    )
                )
            for eps in (1.0, 2.0):
                for method in ("hybrid", "boundary") if boundary else ("hybrid",):
                    if method == "hybrid":
                        operator = fem.matrix(outside, wire.k, eps)
                    else:
                        operator = outside + (outside if eps == 1 else p.medium(eps))
                    # One factorization covers all the wire and generator controls.
                    selected = variants if method == "hybrid" else variants[:1]
                    rx = np.linalg.solve(operator, np.hstack([item[1] for item in selected]))
                    for args, response in zip(selected, np.hsplit(rx, len(selected)), strict=True):
                        variant, rhs, w, test = args
                        result = solve(
                            p, response, rhs, w, test, radiation_check=variant in ("ring", "span")
                        )
                        yield dict(
                            n=index,
                            mhz=mhz,
                            case=case if field is None else f"{case}/{field}",
                            method=method,
                            wire=variant,
                            eps=eps,
                            fe_dof=np.count_nonzero(fem.wavevectors) if method == "hybrid" else 0,
                            surface_dof=p.j.n + p.m.n,
                            **result,
                        )


def rows(group):
    if group == "sweep":
        for n in MARKERS:
            yield from run(n, ["uniform"], controls=n in ANCHORS, boundary=n in PEAK)
    elif group == "controls":
        yield from run(26, ["uniform-check", "fem4", "fem6", "uniform-x", "uniform-y", "uniform-z"])
    elif group == "refine":
        for n in PEAK:
            yield from run(n, ["local-y", "graded", "fine"], boundary=True)
    elif group == "separate":
        for n in PEAK:
            yield from run(n, ["uniform"], field="local-y")
            yield from run(n, ["local-y"], field="uniform")
        yield from run(26, ["graded"], field="deep")
    elif group == "depth":
        for n in PEAK:
            if n != 26:
                yield from run(n, ["graded"], field="deep")
            yield from run(n, ["deep"])


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("group", choices=("sweep", "controls", "refine", "separate", "depth"))
    writer = None
    for row in rows(cli.parse_args().group):
        if writer is None:
            writer = DictWriter(sys.stdout, list(row), lineterminator="\n")
            writer.writeheader()
        writer.writerow({k: f"{v:.12g}" if isinstance(v, float) else v for k, v in row.items()})
        sys.stdout.flush()
