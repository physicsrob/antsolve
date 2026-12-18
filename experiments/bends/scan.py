"""Repartition an unchanged solution to evaluate cuts within its axial panels."""

import csv
from dataclasses import replace
from itertools import islice
import sys

import numpy as np

from . import geometry, local, surface

BASE = np.r_[np.arange(1, 21) / 20, np.arange(11, 21) / 10]
# Follow up the large shift across the .7 m boundary in the initial scan.
FINE = (
    np.array(
        [680, 690, 695, 698, 699, 701, 702, 705, 710, 715, 720, 725, 730, 735, 740, 745, 760, 780]
    )
    / 1000
)
HALVES = np.sort(np.r_[BASE, FINE])
CHECK = np.array([0.3, 0.5, 0.699, 0.7, 0.701, 0.72, 0.73, 0.75, 1.2])


def _split(tube, halves, *, upper_only=False):
    """Straight portions of the specified doublet. Keep all original cuts."""
    rows, edges = [], []
    planes = {0: np.r_[-halves, halves], 2: np.r_[1 + halves, 15 - halves]}
    if upper_only:
        planes[2] = 15 - halves
    for p in range(tube.n):
        internal = []
        for axis, values in planes.items():
            if tube.curvature[p].any() or abs(tube.tangent[p, axis]) < 1 - 1e-12:
                continue
            d = (values - tube.origin[p, axis]) * tube.tangent[p, axis]
            internal = np.sort(d[(d > 1e-11) & (d < tube.length[p] - 1e-11)]) / tube.length[p]
        x = np.r_[0.0, internal, 1.0]
        rows.extend([p] * (len(x) - 1))
        edges.extend(zip(x[:-1], x[1:]))
    return np.asarray(rows), np.asarray(edges)


def _refine(solution, halves, *, upper_only=False):
    """Copy the same polynomial current onto shorter integration intervals."""
    tube = solution.tube
    p, u = _split(tube, halves, upper_only=upper_only)
    du = u[:, 1] - u[:, 0]
    node = np.arange(len(p) + 1)
    node[[0, -1]] = -1
    split = geometry.Tube(
        tube.hz,
        tube.a,
        *tube.frame(p, u[:, 0]),
        tube.curvature[p],
        tube.length[p] * du,
        tube.drive[p],
        tube.section[p],
        np.column_stack((node[:-1], node[1:])),
    )
    axial = (
        solution.axial[p, 0, None, :] * (1 - u[..., None])
        + solution.axial[p, 1, None, :] * u[..., None]
    )
    axial[:, :, 0] += 4 * u * (1 - u) * solution.bubble[p, None]
    return p, replace(
        solution,
        tube=split,
        axial=axial,
        bubble=du**2 * solution.bubble[p],
        hoop=solution.hoop[p],
        weak=None,
    )


def _work(solution, order):
    """Assemble only the reaction for these prescribed currents. No solve."""
    tube = solution.tube
    m = solution.hoop.shape[1] // 2
    pairs = surface.integrate(tube, m, order=order)

    def term(moment, dims):
        response = surface._gram(pairs, dims, 2 * m + 1, True) @ moment.ravel()
        return (moment.conj().ravel() * response).reshape(tube.n, -1).sum(1)

    v = np.column_stack(
        (solution.axial.reshape(tube.n, -1), tube.a * solution.hoop, solution.bubble)
    )
    d = np.column_stack((local._divergence(solution), 4 * solution.bubble / tube.length)) / tube.k
    return 1j * local.ETA * tube.k * (term(v, 3) - term(d, 1))


def _strips(solution, halves, order, *, upper_only=False, source=None):
    """Compare enclosed straight sheet on successive boxes, separately by axis."""
    tube = solution.tube
    mid = tube.frame(np.arange(tube.n), 0.5)[0]
    straight = np.all(tube.curvature == 0, axis=1)
    arm = straight & (abs(tube.tangent[:, 0]) > 1 - 1e-12)
    feed = straight & (abs(tube.tangent[:, 2]) > 1 - 1e-12)
    weak = solution.weak.real * 0.5
    prev = {}
    records = local._records(solution, "doublet", order, halves, source=source)
    if upper_only:
        records = islice(records, len(halves))
    for f, cut in records:
        upper = f.region == "upper"
        edge = 15 - mid[:, 2] if upper else mid[:, 2] - 1
        feeder = weak[feed & (edge < f.half)].sum() + cut[2]
        arms = weak[arm & (abs(mid[:, 0]) < f.half)].sum() + cut[0] if upper else 0.0
        a, b, p = prev.get(f.region, (arms, feeder, f.error))
        if abs((arms - a) + (feeder - b) - (f.error - p)) > 1e-14:
            raise ArithmeticError("strip work fails to explain the box change")
        yield f, arms - a, feeder - b
        prev[f.region] = (arms, feeder, f.error)


def scan(level):
    """Fix the doublet current once, then only change integration boundaries."""
    sol = surface.solve(surface.integrate(geometry.doublet(level), 1, order=8))
    original = {(f.region, f.half): f for f in local.regions(sol)}
    p, probe = _refine(sol, HALVES)
    for order, seam, halves in ((8, 12, HALVES), (10, 16, CHECK)):
        probe.weak = _work(probe, order)
        back = np.zeros_like(sol.weak)
        np.add.at(back, p, probe.weak)
        drift = 0.5 * abs((back - sol.weak).real).sum()
        for f, arm, feed in _strips(probe, halves, seam):
            old = original.get((f.region, f.half))
            shift = f.error - old.error if old else None
            yield (
                level,
                sol.tube.n,
                probe.tube.n,
                order,
                seam,
                f.region,
                f.half,
                0.5 * (1 / sol.z).real,
                f.weak,
                f.seam,
                f.error,
                arm,
                feed,
                drift,
                shift,
            )


def main():
    w = csv.writer(sys.stdout, lineterminator="\n")
    w.writerow(
        (
            "level",
            "solved_panels",
            "integration_panels",
            "work_order",
            "cut_order",
            "region",
            "half_m",
            "accepted_w",
            "weak_w",
            "seam_w",
            "error_w",
            "added_arms_w",
            "added_feeder_w",
            "work_change_l1_w",
            "original_cut_shift_w",
        )
    )
    for level in (1, 2):
        for row in scan(level):
            w.writerow([*row[:7], *("" if x is None else format(x, ".12g") for x in row[7:])])


if __name__ == "__main__":
    main()
