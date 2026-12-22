"""Rounded-bend controls using the earlier reduced wire equation in free space."""

import argparse
from dataclasses import dataclass, replace
from math import ceil, cos, isfinite, log2, pi, sin
from pathlib import Path

import torch

from experiments.galerkin import observe, run
from antsolve import Model, Wire
from antsolve.kernels import NEC2, Plan

WIRE_RADIUS = 0.001
GRADES = {
    "uniform": (),
    "upper": ("upper",),
    "lower": ("lower",),
    "elbows": ("upper", "lower"),
    "tips": ("tip",),
    "all": ("tip", "upper", "lower"),
}


def _turn(vertex, incoming, outgoing, radius, n):
    """Quarter-circle with equal angles and exact tangent endpoints."""

    def point(back, forward):
        return tuple(
            v + radius * (forward * y - back * x)
            for v, x, y in zip(vertex, incoming, outgoing, strict=True)
        )

    arc = [point(1, 0)]
    for i in range(1, n):
        angle = pi * i / (2 * n)
        arc.append(point(1 - sin(angle), 1 - cos(angle)))
    arc.append(point(0, 1))
    return arc


@dataclass(frozen=True)
class Mesh:
    case: str
    factor: int = 4
    chords: int = 4
    radius_mm: int = 10
    drive: int = 3
    lower: int = 4
    grade: str = "uniform"

    @property
    def arm_m(self):
        return {"bend": 0.25, "doublet": 10.0}[self.case]

    def model(self, offset=0.0):
        """Change the distance to both tips while holding bends and drive fixed."""
        q, r, length = self.factor, self.radius_mm / 1000, self.arm_m + offset
        if not (WIRE_RADIUS < r < 0.025 and length > 0.05):
            raise ValueError("radius and arm length are outside this study")
        if min(q, self.chords, self.drive, self.lower) < 1:
            raise ValueError("each span needs at least one segment")
        if self.case == "bend" and self.grade not in ("uniform", "tips"):
            raise ValueError("only the tip split applies to the single bend")

        path = []
        # Split a nominal 25 mm or 2 m segment on the scale of 1.25 or 5 mm.
        depth = max(1, ceil(log2((20 if self.case == "bend" else 400) / q)))
        selected = GRADES[self.grade]
        cuts = [(2**i - 1) / (2**depth - 1) for i in range(depth + 1)]

        def line(a, b, n, left=None, right=None):
            # Subdivide only the outermost segment at each selected feature.
            # Keep its split fractions fixed when moving the tips.
            start, end = left in selected, right in selected
            positions = (cuts if start else [0]) + ([n - t for t in reversed(cuts)] if end else [n])

            counts = [1] * (len(positions) - 1)
            counts[depth if start else 0] = n - int(start) - int(end)
            last = a
            for count, position in zip(counts, positions[1:], strict=True):
                point = (
                    b
                    if position == n
                    else tuple(x + (y - x) * position / n for x, y in zip(a, b, strict=True))
                )
                path.append(Wire(len(path) + 1, count, last, point, WIRE_RADIUS))
                last = point

        def append_turn(arc):
            for a, b in zip(arc, arc[1:]):
                line(a, b, 1)

        x, y, z, down = (1, 0, 0), (0, 1, 0), (0, 0, 1), (0, 0, -1)
        if self.case == "bend":
            hz = 299_792_458
            arc = _turn((0, 0, 0), z, x, r, self.chords)
            line((0, 0, -length), (0, 0, -0.050), 8 * q, "tip")
            line(path[-1].b, (0, 0, -0.025), self.drive)
            port = path[-1].tag
            line(path[-1].b, arc[0], q)
            append_turn(arc)
            line(arc[-1], (length, 0, 0), 10 * q, None, "tip")
        else:
            hz = 7_100_000
            top0 = _turn((0, -0.025, 15), x, down, r, self.chords)
            low0 = _turn((0, -0.025, 1), down, y, 0.005, self.lower)
            low1 = _turn((0, 0.025, 1), y, z, 0.005, self.lower)
            top1 = _turn((0, 0.025, 15), z, x, r, self.chords)
            line((-length, -0.025, 15), top0[0], 5 * q, "tip", "upper")
            append_turn(top0)
            line(top0[-1], low0[0], 7 * q, "upper", "lower")
            append_turn(low0)
            line(low0[-1], low1[0], self.drive)
            port = path[-1].tag
            append_turn(low1)
            line(low1[-1], top1[0], 7 * q, "lower", "upper")
            append_turn(top1)
            line(top1[-1], (length, 0.025, 15), 5 * q, "upper", "tip")
        sources = tuple((port, i + 1, 1 / self.drive) for i in range(self.drive))
        return Model(tuple(path), sources, hz / 1e6)


@torch.no_grad()
def measure(mesh, method="galerkin", *, offset=0.0, fine=False):
    p = Plan(mesh.model(offset))
    g = p.geometry()
    result = run.solve(p, g, method, fine=fine)
    a, b, c = result.currents["abc"]
    mid = a + c
    phase = NEC2.two_pi * g.length / 2
    base = mid - 2 * c * (phase / 2).sin().square()
    delta = b * phase.sin()
    peak = torch.maximum((base + delta).abs(), (base - delta).abs()).max().item()
    # The first (upper) arc contains the first non-axis-aligned segments.
    arc = mid[(g.direction != 0).sum(dim=-1) == 2][: mesh.chords]
    m = result.matrix
    row = dict(
        case=mesh.case,
        hz=round(p.m.f * 1e6),
        method=method,
        radius_mm=mesh.radius_mm,
        factor=mesh.factor,
        chords=mesh.chords,
        lower_chords=mesh.lower if mesh.case == "doublet" else 0,
        drive=mesh.drive,
        grade=mesh.grade,
        segments=p.n,
        arm_m=mesh.arm_m,
        test_order=(18 if fine else 12) if method == "galerkin" else 0,
        source_order=12 if fine else 8,
        offset_m=offset,
        min_length_radius=(g.length / g.radius).min().item(),
        solve_rel=((m @ result.coeff - result.rhs).norm() / result.rhs.norm()).item(),
        asymmetry=((m - m.T).norm() / m.norm()).item(),
        condition=torch.linalg.cond(m).item(),
        peak_end_a=peak,
        arc_peak_a=arc.abs().max().item(),
        arc_step_a=arc.diff().abs().max().item() if len(arc) > 1 else 0.0,
        **observe.metrics(p, g, **result.currents, phi90=pi / 2),
    )
    if any(not isfinite(v) for v in row.values() if isinstance(v, float)):
        raise ArithmeticError((mesh, method, offset, fine))
    return row


def settings(case):
    """Vary passive, chord and drive counts separately, plus tip and corner cuts."""
    base = Mesh(case)
    yield from (replace(base, factor=q) for q in (1, 2, 4, 8))
    yield from (replace(base, chords=n) for n in (1, 2, 8, 16))
    yield from (replace(base, drive=n) for n in (1, 6, 12))
    if case == "doublet":
        yield from (replace(base, lower=n) for n in (1, 2, 8, 16))
        for q in (1, 4):
            yield from (replace(base, factor=q, grade=g) for g in ("upper", "lower", "elbows"))
    for q in (1, 4, 8):
        yield replace(base, factor=q, grade="tips")
        if case == "doublet":
            yield replace(base, factor=q, grade="all")
    for r in (2, 5, 20):
        for n in (4, 8, 16):
            yield replace(base, radius_mm=r, chords=n)


def refined(case, factor=4):
    """A second radius sweep after resolving the ends, drive and doublet elbows."""
    return Mesh(
        case, factor=factor, chords=16, lower=8, drive=6, grade="tips" if case == "bend" else "all"
    )


def cases():
    """Keep the deliberately sub-radius stress tests distinct."""
    for case in ("bend", "doublet"):
        for mesh in settings(case):
            for method in ("galerkin", "center"):
                yield mesh, method, False
        for mesh in (
            Mesh(case),
            Mesh(case, radius_mm=2, chords=16),
            Mesh(case, factor=8),
            Mesh(case, grade="tips" if case == "bend" else "all"),
        ):
            yield mesh, "galerkin", True
        for radius in (2, 5, 10, 20):
            for n in (8, 16):
                yield replace(refined(case), radius_mm=radius, chords=n), "galerkin", False
        yield refined(case, 8), "galerkin", False
        yield refined(case), "galerkin", True
        for n in (24, 32, 40):
            for fine in (False, True):
                yield Mesh(case, radius_mm=2, chords=n), "galerkin", fine


def derivatives(mesh, method):
    """Central differences per metre of arm extension, both tips moving."""
    for frac in (0.001, 0.0005):
        step = mesh.arm_m * frac
        lo, hi = [measure(mesh, method, offset=sign * step) for sign in (-1, 1)]
        fixed = {
            key: value
            for key, value in lo.items()
            if key
            in "case method factor grade chords radius_mm lower_chords drive segments arm_m".split()
        }
        yield dict(
            **fixed,
            step_m=step,
            low_r_ohm=lo["r_ohm"],
            low_x_ohm=lo["x_ohm"],
            high_r_ohm=hi["r_ohm"],
            high_x_ohm=hi["x_ohm"],
            dr_ohm_m=(hi["r_ohm"] - lo["r_ohm"]) / (2 * step),
            dx_ohm_m=(hi["x_ohm"] - lo["x_ohm"]) / (2 * step),
        )


def slopes():
    for case in ("bend", "doublet"):
        graded = "tips" if case == "bend" else "all"
        for mesh in (
            Mesh(case, 1),
            Mesh(case),
            Mesh(case, 8),
            Mesh(case, grade=graded),
            Mesh(case, chords=8),
        ):
            for method in ("galerkin", "center"):
                yield from derivatives(mesh, method)
        for q in (4, 8):
            yield from derivatives(refined(case, q), "galerkin")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    dest = parser.parse_args().output
    dest.mkdir(parents=True, exist_ok=True)
    torch.set_num_threads(1)
    with (dest / "wire.csv").open("w", newline="") as f:
        run.write((measure(m, method, fine=fine) for m, method, fine in cases()), f)
    with (dest / "wire_slopes.csv").open("w", newline="") as f:
        run.write(slopes(), f)


if __name__ == "__main__":
    main()
