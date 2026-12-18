"""Move the arm cuts at fixed count and scan the upper region again."""

import argparse
from dataclasses import replace
from pathlib import Path
import sys

import numpy as np

from . import geometry, fields, local, reaction, scan, surface, tables

LAYOUTS = ("original", "one", "smooth")
LEVELS = (1, 2)


def mesh(level, layout):
    """Reposition only the nodes in the two straight sections beyond 0.7 m."""
    base = geometry.doublet(level)
    if layout == "original":
        return base
    right = base.section == base.section[-1]
    x = np.r_[base.origin[right, 0], 10.0]
    if layout == "one":
        x[1] = x[0] + 0.2 / level
    elif layout == "smooth":
        # Keep the final 3q tip-graded panels. Over the first 7q use
        # cubic Hermite interpolation, matching the spacing of the
        # adjacent rules at x=.7 and x=10−9.3·.3³ in the continuous limit.
        n = 7 * level
        u = np.arange(n + 1) / n
        left = 7 * 0.2
        right_slope = 3 * 9.3 * 0.3**2 * 0.7
        x[: n + 1] = (
            x[0]
            + (x[n] - x[0]) * u**2 * (3 - 2 * u)
            + u * (1 - u) * (left * (1 - u) - right_slope * u)
        )
    else:
        raise ValueError("unknown arm layout")
    origin, length = base.origin.copy(), base.length.copy()
    for rows, pos in ((right, x), (base.section == base.section[0], -x[::-1])):
        origin[rows, 0] = pos[:-1]
        length[rows] = np.diff(pos)
    return replace(base, origin=origin, length=length)


def locations():
    """Use the same measurement faces for all six solutions."""
    values = [0.05, *np.arange(1, 61) / 10]
    for b in (0.7, 0.8, 0.9):
        values.extend(
            b
            + np.array(
                [-0.03, -0.001, 0.001, 0.005, 0.01, 0.015, 0.02, 0.025, 0.03, 0.035, 0.04, 0.05]
            )
        )
    for q in LEVELS:
        for layout in LAYOUTS:
            t = mesh(q, layout)
            cuts = np.r_[abs(t.origin[:, 0]), 15 - t.origin[:, 2]]
            for b in cuts[(cuts > 0.9001) & (cuts < 5.98)]:
                values.extend((b - 0.02, b, b + 0.02))
    return np.unique(np.round(values, 12))


def arm_jump(sol, radius):
    """Coefficient in W/m of the logarithmic real work density on both arms."""
    t = sol.tube
    j = np.flatnonzero(abs(abs(t.origin[:, 0]) - radius) < 1e-11)
    if not len(j):
        return 0.0
    if len(j) != 2 or not np.all(abs(t.tangent[j, 0]) > 1 - 1e-12):
        raise ValueError("use interior cuts on the paired straight arms")
    mean = local._divergence(sol)
    slope = 4 * sol.bubble / t.length
    jump = mean[j] - mean[j - 1]
    jump[:, 0] += slope[j] + slope[j - 1]
    work = sol.axial[j, 0].conj() * jump
    work[:, 1:] *= 0.5
    return -surface.ETA * np.imag(work.sum()) / (8 * np.pi**2 * t.k * t.a)


def _work(test, source):
    """Only split the test panels, retaining the original source coefficients."""
    m = source.hoop.shape[1] // 2
    v, d = reaction._moments(source, m)
    tv, td = reaction._moments(test, m)
    out = np.empty(test.tube.n, complex)
    split = v.shape[1] ** 2
    for rows, blocks in surface._cross_rows(test.tube, source.tube, m, order=8):

        def apply(left, raw, right):
            n = right.shape[1]
            z = raw.reshape(*raw.shape[:2], n, n)
            return np.einsum("ia,ijab,jb->i", left[rows].conj(), z, right)

        out[rows] = apply(tv, blocks[:, :, :split], v) - apply(td, blocks[:, :, split:], d)
    return 1j * surface.ETA * source.tube.k * out


def experiment(level, layout, halves, reference):
    tube = mesh(level, layout)
    sol = surface.solve(surface.integrate(tube, 1, order=8))
    metrics, pattern = fields.measure(sol)
    if reference is None:
        reference = (sol.z, pattern)
    key = dict(level=level, layout=layout)
    parent, probe = scan._refine(sol, halves, upper_only=True)
    probe.weak = _work(probe, sol)
    back = np.zeros_like(sol.weak)
    np.add.at(back, parent, probe.weak)
    drift = 0.5 * abs((back - sol.weak).real).sum()
    rows = []
    for f, arm, feed in scan._strips(probe, halves, 8, upper_only=True, source=(sol, parent)):
        rows.append(
            dict(**key, half_m=f.half, upper_w=f.error, added_arms_w=arm, added_feeder_w=feed)
        )
    peak = max(rows, key=lambda r: abs(r["upper_w"]))
    summary = dict(
        **key,
        panels=tube.n,
        integration_panels=probe.tube.n,
        work_change_l1_w=drift,
        peak_half_m=peak["half_m"],
        peak_w=peak["upper_w"],
        z_change_rel=abs(sol.z / reference[0] - 1),
        **fields.compare_patterns(pattern, reference[1]),
        **metrics,
    )
    return summary, rows, reference


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    halves = locations()
    summary, rows = [], []
    for q in LEVELS:
        reference = None
        for layout in LAYOUTS:
            print("level", q, layout, len(halves), "locations", file=sys.stderr, flush=True)
            result, data, reference = experiment(q, layout, halves, reference)
            summary.append(result)
            rows.extend(data)
    tables.save(args.out, "transition", summary)
    tables.save(args.out, "transition_cuts", rows)


if __name__ == "__main__":
    main()
