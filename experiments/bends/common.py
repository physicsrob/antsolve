"""Unequal reaches excite common current, keeping the line and drive unchanged."""

import argparse
from pathlib import Path

import numpy as np

from . import fields, geometry, surface, tables, tem


def components(sol):
    """Both signed +z currents along the paired straight verticals."""
    tube = sol.tube
    straight = ~tube.curvature.any(axis=-1)
    up = np.flatnonzero(straight & (tube.tangent[:, 2] == 1))
    down = np.flatnonzero(straight & (tube.tangent[:, 2] == -1))[::-1]
    if not (
        np.allclose(tube.length[down], tube.length[up], atol=1e-12, rtol=0)
        and np.allclose(
            tube.origin[down, 2] - tube.length[down], tube.origin[up, 2], atol=1e-12, rtol=0
        )
    ):
        raise ValueError("paired cuts must coincide along z")
    # Three-point Gauss integrates the squared magnitude of a quadratic exactly.
    x, w = np.polynomial.legendre.leggauss(3)
    u = (1 + x[None, :]) * 0.5
    a = fields._sample(sol, up[:, None], u)[..., 0]
    b = -fields._sample(sol, down[:, None], 1 - u)[..., 0]
    weight = tube.length[up, None] * w / (2 * tube.length[up].sum())
    return (a + b) / 2, (a - b) / 2, weight


def measure(sol):
    cm, dm, w = components(sol)
    zplus, zminus = [tem.sample(sol, 8.0, s)[0] for s in (1, -1)]
    cm8 = (zplus + zminus) * 0.5
    dm8 = (zplus - zminus) * 0.5
    obs, pattern = fields.measure(sol)
    cm_rms = np.sqrt(np.sum(w * abs(cm) ** 2))
    dm_rms = np.sqrt(np.sum(w * abs(dm) ** 2))
    return (
        dict(
            r_ohm=sol.z.real,
            x_ohm=sol.z.imag,
            accepted_w=obs["accepted_w"],
            defect_pp=obs["defect_pp"],
            cm_rms_a=cm_rms,
            dm_rms_a=dm_rms,
            cm_dm_ratio=cm_rms / dm_rms,
            cm8_real_a=cm8.real,
            cm8_imag_a=cm8.imag,
            dm8_real_a=dm8.real,
            dm8_imag_a=dm8.imag,
        ),
        pattern,
    )


def experiment(q, step, mmax, threads):
    def run(shift):
        pairs = surface.integrate(geometry.doublet(q, exchange=shift), mmax, threads=threads)
        return [measure(surface.solve(pairs, m)) for m in range(mmax + 1)]

    positive = run(step)
    # With equal reaches a half-turn maps the geometry to itself.
    negative = run(-step) if step else positive
    for m, ((row, original), (other, pattern)) in enumerate(zip(positive, negative, strict=True)):
        rotated = -np.roll(pattern.reshape(12, 24, 2), 12, axis=1).reshape(-1, 2)
        keys = ("r_ohm", "x_ohm", "cm8_real_a", "cm8_imag_a", "dm8_real_a", "dm8_imag_a")
        yield dict(
            level=q,
            m=m,
            exchange_m=step,
            **row,
            **{"reversed_" + k: other[k] for k in keys},
            mirror_pattern_rel=fields.compare_patterns(rotated, original)["pattern_rel"],
        )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument("--threads", type=int, default=1)
    args = p.parse_args()
    rows = [
        row
        for q, m in ((1, 2), (2, 2), (3, 1))
        for h in (0, 0.005, 0.010, 1.0)
        for row in experiment(q, h, m, args.threads)
    ]
    tables.save(args.out, "common", rows)


if __name__ == "__main__":
    main()
