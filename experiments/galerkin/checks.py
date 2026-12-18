"""Interior field samples, integrated work and separate single-thread solver costs."""

import argparse
from statistics import median
from time import perf_counter

import numpy as np
import torch

from compatibility.validation.mesh.theory import account
from necneo.kernels import Plan

from .meshes import F0, cases, dipole, feeder, graded
from .run import identify, methods, solve, write


def _fixture(name, n=1, p=1):
    return next(s for s in cases() if s.case == name and s.count == n and s.parts == p)


def probe_cases():
    yield dipole()
    yield dipole(move="drive")
    yield dipole(move="tip")
    yield dipole(37)
    yield dipole(64, 6)
    yield dipole(hz=550_000_000)
    yield from (
        s for s in graded() if s.case == "graded" and s.frequency_hz == F0 and s.count == 24
    )
    for name in ("half", "bend", "parallel_lines", "doublet"):
        for count, parts in ((1, 1), (4, 1), (4, 4)):
            yield _fixture(name, count, parts)
    for k in (1, 4):
        for move in ("uniform", "arms", "shack", "both"):
            yield feeder(k, move)


def probes():
    """Two interior observations per segment, length-weighted and unweighted peaks."""
    from .probes import residual

    for s in probe_cases():
        plan = Plan(s.model)
        g = plan.geometry()
        length = g.length.numpy()
        driven = plan.voltage.numpy() != 0
        for method in methods(s):
            currents = solve(plan, g, method).currents
            lo, hi = (residual(plan, g, order=n, **currents) for n in (16, 24))
            square = (abs(hi) ** 2).mean(axis=1)

            def rms(mask):
                return float(np.sqrt(np.average(square[mask], weights=length[mask])))

            yield dict(
                **identify(s, method),
                rms_v_m=float(np.sqrt(np.average(square, weights=length))),
                passive_rms_v_m=rms(~driven),
                driven_rms_v_m=rms(driven),
                max_v_m=float(abs(hi).max()),
                max_order_delta_v_m=float(abs(hi - lo).max()),
            )


def work():
    """Evaluate the residual work independently via direct electric field integrals."""
    for s in (
        dipole(),
        _fixture("bend"),
        _fixture("parallel_lines"),
        feeder(1),
        feeder(2, spacing=0.1),
    ):
        p = Plan(s.model)
        g = p.geometry()
        for method in ("legacy", "center", "galerkin"):
            abc = solve(p, g, method).currents["abc"]
            for order in (12, 18):
                d, _, _ = account(p, g, abc, order)
                residual = d["variation_drive_W"] + d["variation_passive_W"] + d["center_W"]
                yield dict(
                    **identify(s, method),
                    order=order,
                    work_w=float(d["accepted_W"] + d["averaging_W"]),
                    radiated_w=float(d["far_W"]),
                    operator_w=float(d["operator_W"]),
                    residual_w=float(residual),
                )


def cost(repeats=7):
    """Warm common solve path including matrix construction and current recovery."""
    for s in (dipole(), dipole(64, 6), _fixture("parallel_lines", 2, 2), feeder(1), feeder(4)):
        p = Plan(s.model)
        g = p.geometry()
        elapsed = {m: [] for m in methods(s)}
        unknowns = {}
        for rep in range(repeats + 1):
            # Cycle the method order. Drop the first trial for each sample.
            order = methods(s)
            i = rep % len(order)
            for m in order[i:] + order[:i]:
                start = perf_counter()
                result = solve(p, g, m)
                duration = perf_counter() - start
                unknowns[m] = len(result.coeff)
                if rep:
                    elapsed[m].append(1000 * duration)
                del result
        for m, times in elapsed.items():
            yield dict(
                **identify(s, m),
                segments=p.n,
                unknowns=unknowns[m],
                repeats=repeats,
                min_ms=round(min(times), 3),
                median_ms=round(median(times), 3),
                max_ms=round(max(times), 3),
            )


@torch.no_grad()
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    studies = {"probes": probes, "work": work, "cost": cost}
    parser.add_argument("study", choices=studies)
    args = parser.parse_args()
    torch.set_num_threads(1)
    write(studies[args.study]())


if __name__ == "__main__":
    main()
