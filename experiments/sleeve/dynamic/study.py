"""Replace only the jacket response by its static limit at fixed metal current."""

import csv
from argparse import ArgumentParser
from dataclasses import dataclass
from math import pi
from pathlib import Path

import numpy as np
import torch

from antsolve.solvers._conventions import ETA, K_PER_HZ
from antsolve.solvers.axial import _feed, _fronts, _meridian
from antsolve.solvers.axial._types import Section

from ..axial.regions import components
from ..axial.study import CASES, EPS, GRIDS
from .check import runs


def extend(axis, air, p, reach):
    """Continue in ordinary space past the start of the wave absorber."""
    edges = list(axis[::p][axis[::p] <= air])
    step = edges[-1] - edges[-2]
    while edges[-1] + 1.25 * step < reach:
        edges.append(edges[-1] + step)
        step *= 1.6
    return _meridian._nodes(np.array(edges + [reach]), p)


@dataclass
class State:
    reaction: complex
    residual: float
    gradients: list[np.ndarray]

    def product(self, other):
        """Unconjugated gradient products, indexed by strip and field component."""
        return np.array(
            [
                (u * v).sum(axis=(1, 2, 3, 4))
                for u, v in zip(self.gradients, other.gradients, strict=True)
            ]
        )

    def heat(self, eps, factor, z):
        """Jacket power from the unit-current field, rescaled to 1 V peak."""
        norm = sum(np.vdot(u, u).real for u in self.gradients)
        return (1 / eps).imag * norm / factor.imag / abs(z) ** 2


class Response:
    """Condense the upper meridian to outside minus inside trace on the metal."""

    def __init__(self, section, k, rule, eps, reach=None):
        self.section = section
        self.factor = 2j * pi * k / ETA
        self.eps = eps
        r, z, p, ar, az = _meridian._grid(section, k, rule)
        if reach is not None:
            run = reach * 2 * pi / k
            cut = np.searchsorted(r, section.radius)
            r = np.insert(extend(np.delete(r, cut), ar, p, run), cut, section.radius)
            z = extend(z, az, p, run)
            ar = az = 2 * run  # No stretching in either static problem.
            k = 0.0
        self.r, self.z, self.degree = r, z, p
        re, ze, labels, cells = _meridian._connect(section, r, z, p)
        self.labels, self.cells = labels, cells
        self.elements = _meridian._Elements(
            section, k, re, ze, p, ar, az, torch.tensor(eps, dtype=torch.complex128)
        )
        self.cut = np.searchsorted(r, section.radius)
        self.tip = n = np.searchsorted(z, section.length / 2)
        self.traces = labels[self.cut : self.cut + 2, :n]
        counts = np.bincount(cells.ravel())
        # An extra occurrence retains both metal traces at the top front.
        counts[self.traces] += 1
        self.tree, keys, _ = _fronts._partition(
            cells, counts, slice(0, len(re) - 1), slice(0, len(ze) - 1)
        )
        np.testing.assert_array_equal(keys, self.traces.ravel())
        self.zero = torch.zeros(labels.size, dtype=torch.complex128)
        form, _, self.steps = self.tree.eliminate(self.zero, self.elements)
        # Write (Q_in, Q_out) = (U, U+I) and eliminate U.
        common = form[:n, :] + form[n:, :]
        u = torch.linalg.solve(common[:, :n] + common[:, n:], -common[:, n:])
        self.lift = torch.cat((u, u + torch.eye(n)))
        self.matrix = (form[n:, :] @ self.lift).numpy() * (2 / self.factor)

    def weights(self, k):
        rhs = _feed.source(self.section, k, self.r, self.z, self.degree)
        return 2 * rhs[self.cut + 1, : self.tip] / self.factor

    def recover(self, current):
        boundary = self.lift @ torch.from_numpy(current)
        data = []
        self.tree.recover(self.steps, boundary, data)
        indices, values = zip(*data, strict=True)
        u = self.zero.index_copy(0, torch.cat(indices), torch.cat(values))
        inside, outside = self.traces
        u[inside], u[outside] = boundary.chunk(2)
        self.q = u[torch.from_numpy(self.labels)]
        load = torch.from_numpy((self.factor / 2) * (self.matrix @ current))
        rhs = self.zero.clone()
        rhs[inside], rhs[outside] = -load, load
        residual = self.elements.residual(self.cells, u, rhs)
        if not residual < 1e-4:
            raise ArithmeticError(f"unresolved constrained meridian residual {residual:.5g}")
        s = self.section
        cuts = (0, s.span / 2 + s.radius, s.end - 5 * s.radius, s.end)
        gradients = [components(self, a, b) for a, b in zip(cuts[:-1], cuts[1:], strict=True)]
        return State(self.reaction(), residual, gradients)

    def reaction(self):
        """Stationary form at unit terminal current, with directional constant removal."""
        e, n = self.elements, self.degree + 1
        q = self.q.numpy().ravel()[self.cells].reshape(*self.cells.shape[:2], n, n)

        def product(f, r, z):
            return (f * (r[:, None] @ f @ z.swapaxes(-1, -2))).sum(axis=(-2, -1))

        stiff = product(q - q[:, :, :1], e.kr, e.mz) + product(q - q[:, :, :, :1], e.mr, e.kz)
        stiff[e.coat] /= self.eps
        return 2 / self.factor * (stiff - e.k**2 * product(q, e.mr, e.mz)).sum()


def normalized(matrix, w):
    current = np.linalg.solve(matrix, w)
    return current / (w @ current)


def solve(name, grid, reach, case):
    length, span, frequency, radius, outer = CASES[name]
    s = Section(length, radius, span, inner=radius, outer=outer, end=length / 2)
    k = frequency * K_PER_HZ
    rule = GRIDS[name][grid]
    if isinstance(rule, int):
        rule = _meridian._rule(rule)
    eps = EPS[case]
    air, full = (Response(s, k, rule, e) for e in (1, eps))
    vacuum, static = (Response(s, k, rule, e, reach) for e in (1, eps))
    np.testing.assert_array_equal(air.z[: air.tip], vacuum.z[: vacuum.tip])
    w = air.weights(k)
    i = normalized(full.matrix, w)
    j = normalized(air.matrix + static.matrix - vacuum.matrix, w)
    f = full.recover(i)
    a, s, v = (op.recover(j) for op in (air, static, vacuum))
    zf = f.reaction
    zh = a.reaction + s.reaction - v.reaction
    # Test each material change with the same pair of currents. Both
    # vacuum fields use j and both dielectric fields use i.
    t = static.recover(i)
    parts = 2 * (1 / eps - 1) / air.factor * (v.product(t) - a.product(f))
    ai, vi = air.recover(i), vacuum.recover(i)
    fixed = ai.reaction + t.reaction - vi.reaction - zf
    row = dict(
        name=name,
        grid=grid,
        reach=reach,
        case=case,
        residual=max(field.residual for field in (f, a, s, v, t, ai, vi)),
        full_W=f.heat(eps, air.factor, zf),
        hybrid_W=s.heat(eps, air.factor, zh),
    )
    for key, value in zip(
        ("full", "hybrid", "fixed", "radial", "axial", "drive", "arm", "tip"),
        (zf, zh, fixed, *parts.sum(axis=0), *parts.sum(axis=1)),
        strict=True,
    ):
        row[key + "_R"] = value.real
        row[key + "_X"] = value.imag
    print(name, grid, reach, case, "hybrid minus full [mΩ]", (zh - zf) * 1e3, flush=True)
    return row


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    torch.set_num_threads(1)
    with args.output.open("w", newline="") as stream:
        writer = None
        for parameters in runs():
            row = solve(*parameters)
            if writer is None:
                writer = csv.DictWriter(stream, fieldnames=row.keys(), lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            stream.flush()
