"""Reconstruct NBS TN 1089 height scans with the same requested splits in both methods."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from functools import lru_cache, partial
import math
from multiprocessing import get_context
from pathlib import Path
import re

import torch

from antsolve import DefaultSolver
from antsolve.design import PerfectGround
from antsolve.solvers.problem import Conditions, Sampling, Voltage, Wires
from ..nbs.replay import Z0, model, pairs, transmission
from .native import emit, run, verify, wire


@lru_cache(None)
def spacing(half, mesh):
    if mesh == "equal":
        return 2 * half / 17, None
    gap = 0.010
    if mesh == "original":
        return gap, None
    if mesh != "graded":
        raise ValueError("mesh")
    arm = half - gap / 2
    lo, hi = 0.0, 2.0
    for _ in range(60):
        r = 0.5 * (lo + hi)
        if gap * sum(r**i for i in range(1, 9)) < arm:
            lo = r
        else:
            hi = r
    sizes = [Fraction(r**i) for i in range(1, 9)]
    return gap, tuple(size / sum(sizes) for size in sizes)


def graded_model(pair, solver=None):
    """Make all 17 intervals explicit so only the very last ones get rim cuts."""
    gap, widths = spacing(pair.half_m, "graded")
    arm = pair.half_m - gap / 2
    plus = [gap / 2 + arm * float(sum(widths[:i])) for i in range(9)]
    stations = [-s for s in reversed(plus)] + plus
    if not all(0.6 < b / a < 1.6 for a, b in zip(widths, widths[1:])):
        raise ValueError("expected gradual changes")

    def dipole(x, z):
        return tuple(
            torch.tensor(
                (x, s, z) if pair.pol == "h" else (x, 0, z + s), dtype=torch.float64
            )
            for s in stations
        )

    tx = dipole(0, 2)
    ends = tuple((i, i + 1) for i in range(35) if i != 17)
    radii = (torch.tensor(pair.radius_m, dtype=torch.float64),) * 34
    sampling = Sampling.from_counts((1,) * 34, 1)
    solver = DefaultSolver() if solver is None else solver
    conditions = Conditions(ground=PerfectGround(), jump_positions=())
    drives = (Voltage(8, 1.0), Voltage(25, 1.0))

    def sample(cm):
        wire = Wires(tx + dipole(pair.distance_m, cm / 100), ends, radii)
        system = solver.prepare(wire, sampling, pair.mhz * 1e6, conditions=conditions)
        return transmission(system.multiport(drives).admittance_s)

    return sample


def geometry(pair, cm, mesh):
    cards = ["CE"]
    gap, widths = spacing(pair.half_m, mesh)
    for i, (x, height) in enumerate(((0, 2), (pair.distance_m, cm / 100))):

        def point(s):
            return (x, s, height) if pair.pol == "h" else (x, 0, height + s)

        ends = (-pair.half_m, -gap / 2, gap / 2, pair.half_m)
        for j, count in enumerate((8, 1, 8)):
            tag = 3 * i + j + 1
            a, b = ends[j : j + 2]
            if count == 1 or widths is None:
                cards.append(wire(tag, count, point(a), point(b), pair.radius_m))
                continue
            frac = Fraction(0)
            last = point(a)
            for step in reversed(widths) if j == 0 else widths:
                frac += step
                end = point(a + (b - a) * float(frac)) if frac < 1 else point(b)
                cards.append(wire(tag, 1, last, end, pair.radius_m))
                last = end
    return "\n".join([*cards, "GE 1", "GN 1", f"FR 0 1 0 0 {pair.mhz}"]) + "\n"


def loaded(pair, cm, mesh, extended):
    # One volt open circuit, 100 ohm source and load resistances.
    extra = "EK 0\n" if extended else ""
    return (
        geometry(pair, cm, mesh)
        + extra
        + (f"LD 4 2 1 1 {Z0}\nLD 4 5 1 1 {Z0}\nEX 0 2 1 0 1\nPT 0 5 1 1\nXQ\nEN\n")
    )


def observations(build, pair, heights, mesh, extended, runner=run):
    for i in range(0, len(heights), 12):
        cms = heights[i : i + 12]
        report = runner(build, [loaded(pair, cm, mesh, extended) for cm in cms])
        blocks = report.split("CURRENTS AND LOCATION")[1:]
        for cm, block in zip(cms, blocks, strict=True):
            (line,) = re.findall(r"^ +26 +5 +[^\n]+", block, re.M)
            fields = line.split()
            current = complex(*map(float, fields[6:8]))
            mag = abs(current)
            if len(fields) != 10 or not math.isclose(
                mag, float(fields[8]), rel_tol=1.2e-4
            ):
                raise ValueError("unexpected receiver current")
            # P_load = R*|I|²/2, P_available = 1/(8R), |S21| = 2R*|I|.
            ratio = 2 * Z0 * mag
            if not 0 < ratio < 1:
                raise ValueError("unexpected transmission")
            yield cm, -20 * math.log10(ratio)


@torch.no_grad()
def scan(pair, *, build, mesh, extended, smoke, runner=run):
    torch.set_num_threads(1)
    heights = [200] if smoke else pair.scan_cm
    gap, _ = spacing(pair.half_m, mesh)
    if build is None:
        sample = (
            graded_model(pair) if mesh == "graded" else model(pair, span_mm=1000 * gap)
        )
        values = [(cm, sample(cm)[0]) for cm in heights]
    else:
        values = list(observations(build, pair, heights, mesh, extended, runner))
    if len(values) != len(heights):
        raise ValueError("incomplete scan")
    height, loss = min(values, key=lambda p: p[1])
    return dict(
        mhz=pair.mhz,
        pol=pair.pol,
        separation_m=pair.distance_m,
        samples=len(heights),
        rx_cm=height,
        loss_db=f"{loss:.6f}",
    )


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    group = p.add_mutually_exclusive_group(required=True)
    group.add_argument("--build", type=Path, help="Fortran build directory")
    group.add_argument("--default", action="store_true")
    p.add_argument(
        "--mesh", choices=("original", "graded", "equal"), default="original"
    )
    p.add_argument("--jobs", type=int, default=1)
    p.add_argument("--ek", action="store_true", help="NEC-2 extended wire kernel")
    p.add_argument("--smoke", action="store_true")
    p.add_argument("--mhz", type=int, choices=sorted({q.mhz for q in pairs()}))
    args = p.parse_args()
    if args.build:
        verify(args.build)
    elif args.ek:
        p.error("--ek is a historical control")
    cases = [v for v in pairs() if not args.mhz or v.mhz == args.mhz]
    fn = partial(
        scan, build=args.build, mesh=args.mesh, extended=args.ek, smoke=args.smoke
    )
    if args.jobs == 1:
        emit(map(fn, cases))
    else:
        with ProcessPoolExecutor(args.jobs, mp_context=get_context("spawn")) as pool:
            emit(pool.map(fn, cases))
