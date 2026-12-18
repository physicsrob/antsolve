"""Two uses of reciprocity. Attribute angular corrections and check tip derivatives."""

import argparse
from pathlib import Path

import numpy as np

from . import fields, geometry, local, surface
from .tables import save


def _moments(sol, m):
    """Vector and divergence/k coefficients, zero-padding missing harmonics."""
    tube = sol.tube
    size = 2 * m + 1
    v = np.zeros((tube.n, 3 * size + 1), complex)
    s = np.zeros((tube.n, size + 1), complex)
    kept = sol.hoop.shape[-1]
    v[:, :kept] = sol.axial[:, 0]
    v[:, size : size + kept] = sol.axial[:, 1]
    v[:, 2 * size : 2 * size + kept] = tube.a * sol.hoop
    v[:, -1] = sol.bubble
    s[:, :kept] = local._divergence(sol) / tube.k
    s[:, -1] = 4 * sol.bubble / (tube.k * tube.length)
    return v, s


def bilinear(pairs, left, right):
    """Unconjugated test times operator times trial, grouped by testing panel."""

    def dot(a, b, dims):
        y = surface._gram(pairs, dims, 2 * pairs.m + 1, True) @ b.ravel()
        return (a * y.reshape(a.shape)).sum(axis=1)

    vector = dot(left[0], right[0], 3)
    scalar = dot(left[1], right[1], 1)
    return 1j * surface.ETA * pairs.tube.k * (vector - scalar)


def angular_shift(pairs, base, full):
    """Reciprocity identity for nested modal spaces with identical drive."""
    v, s = _moments(full, pairs.m)
    v[:, [0, 2 * pairs.m + 1, -1]] = 0
    s[:, [0, -1]] = 0
    return base.z * full.z * bilinear(pairs, (v, s), _moments(base, pairs.m))


def partitions(tube, name):
    """Compare locations with the same coordinates on every level."""
    mid = tube.frame(np.arange(tube.n), 0.5)[0]
    if name == "bend":
        inside = abs(mid).max(axis=1) < 0.022
        return dict(turn=inside, legs=~inside)
    upper = abs(mid - [0, 0, 15]).max(axis=1) < 0.3
    lower = abs(mid - [0, 0, 1]).max(axis=1) < 0.3
    line = (abs(tube.tangent[:, 2]) > 0.99) & ~(upper | lower)
    arms = ~(upper | lower | line)
    return dict(upper=upper, drive=lower, lines=line, arms=arms)


def restrict(name, tube, level, threads):
    """Compare a signed reaction decomposition with actual constrained solves."""
    pairs = surface.integrate(tube, 1, threads=threads)
    base = surface.solve(pairs, 0)
    full = surface.solve(pairs, 1)
    reference = fields.measure(full)[1]
    shift = angular_shift(pairs, base, full)
    masks = partitions(tube, name)
    if name == "doublet":
        masks["both_ends"] = masks["upper"] | masks["drive"]
        masks["except_arms"] = ~masks["arms"]
    masks["all"] = np.ones(tube.n, bool)
    for region, mask in masks.items():
        sol = full if mask.all() else surface.solve(pairs, 1, angular_panels=mask)
        vals, p = fields.measure(sol)
        contrib = shift[mask].sum()
        yield dict(
            case=name,
            level=level,
            region=region,
            panels=tube.n,
            active=int(mask.sum()),
            unknowns=sol.unknowns,
            base_unknowns=base.unknowns,
            full_unknowns=full.unknowns,
            r0_ohm=base.z.real,
            x0_ohm=base.z.imag,
            r_full_ohm=full.z.real,
            x_full_ohm=full.z.imag,
            reaction_dr_ohm=contrib.real,
            reaction_dx_ohm=contrib.imag,
            restricted_dr_ohm=(sol.z - base.z).real,
            restricted_dx_ohm=(sol.z - base.z).imag,
            gap_ohm=abs(sol.z - full.z),
            power_defect_pp=vals["defect_pp"],
            **fields.compare_patterns(p, reference),
        )


def fixed_current(pairs, sol):
    """Keep axial current vs panel fraction and integrated hoop current fixed."""
    t = pairs.tube
    v, s = _moments(sol, pairs.m)
    ratio = sol.tube.length[:, None] / t.length[:, None]
    v[:, 2 * (2 * pairs.m + 1) : -1] *= ratio
    s *= ratio
    if not np.array_equal(t.drive * t.length, sol.tube.drive * sol.tube.length):
        raise ValueError("a changing drive requires differentiating the right hand side")
    return bilinear(pairs, (v, s), (v, s)).sum()


def derivative(name, level, m, threads):
    """Approximate derivatives of operator and solved impedance separately."""
    factory, reach, step = (
        (geometry.bend, 0.25, 0.00025) if name == "bend" else (geometry.doublet, 10.0, 0.010)
    )
    base = surface.solve(surface.integrate(factory(level), m, threads=threads))
    for factor in (1, 2, 4, 8):
        h = step / factor
        responses = []
        for direction in (-1, 1):
            shape = factory(level, reach=reach + direction * h)
            pairs = surface.integrate(shape, m, threads=threads)
            term = fixed_current(pairs, base)
            responses.append([term, surface.solve(pairs).z])
            del pairs
        q, z = (np.array(responses[1]) - np.array(responses[0])) / (2 * h)
        sensitivity = q * base.z**2
        yield dict(
            case=name,
            level=level,
            m=m,
            step_m=h,
            fd_dr_ohm_m=z.real,
            fd_dx_ohm_m=z.imag,
            fixed_dr_ohm_m=sensitivity.real,
            fixed_dx_ohm_m=sensitivity.imag,
            gap_ohm_m=abs(sensitivity - z),
        )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("study", choices=("regions", "derivatives"))
    p.add_argument("out", type=Path)
    p.add_argument("--threads", type=int, default=1)
    args = p.parse_args()
    if args.study == "regions":
        rows = []
        for name, factory, levels in [
            ("bend", geometry.bend, (1, 2, 4, 8)),
            ("doublet", geometry.doublet, (1, 2, 3, 4)),
        ]:
            for q in levels:
                rows.extend(restrict(name, factory(q), q, args.threads))
        save(args.out, "regions", rows)
    else:
        rows = []
        for name, q, m in [("bend", 2, 2), ("bend", 4, 2), ("doublet", 2, 2), ("doublet", 4, 1)]:
            rows.extend(derivative(name, q, m, args.threads))
        save(args.out, "derivatives", rows)


if __name__ == "__main__":
    main()
