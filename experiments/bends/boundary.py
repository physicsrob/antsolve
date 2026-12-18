"""Test the PEC boundary with angular modes omitted from a surface solve."""

import argparse
import csv
import sys
from types import SimpleNamespace

import numpy as np

from . import geometry, surface


def _source(tube, solution, size):
    """Physical current and divergence coefficients padded to the test bandwidth."""
    n = tube.n
    size_in = solution.axial.shape[-1]
    if solution.tube is not tube or size_in > size:
        raise ValueError("solutions must share a mesh and fit the test harmonics")

    vector = np.zeros((n, 3 * size + 1), complex)
    shapes = vector[:, :-1].reshape(n, 3, size)
    shapes[:, :2, :size_in] = solution.axial
    shapes[:, 2, :size_in] = tube.a * solution.hoop
    vector[:, -1] = solution.bubble

    # div(s) = dI/ds + dH/dphi. The bubble adds a linear (1-2u) component.
    charge = np.zeros((n, size + 1), complex)
    charge[:, :size_in] = (solution.axial[:, 1] - solution.axial[:, 0]) / tube.length[:, None]
    harmonic = np.arange(1, size_in // 2 + 1)
    charge[:, 1:size_in:2] += harmonic * solution.hoop[:, 2::2]
    charge[:, 2:size_in:2] -= harmonic * solution.hoop[:, 1::2]
    charge[:, -1] = 4 * solution.bubble / tube.length

    return vector, charge


def moments(tests, solutions, m, *, order=8, threads=1):
    """Voltage moments of each solution on a separate mesh of the same tube.

    Assemble each pair of endpoints into a continuous axial hat before
    interpreting a voltage. The individual contributions omit rim terms.
    """
    tube = solutions[0].tube
    size = 2 * m + 1
    vectors, charges = zip(*(_source(tube, s, size) for s in solutions), strict=True)
    v = np.stack(vectors, axis=-1)
    q = np.stack(charges, axis=-1)
    count = len(solutions)
    e = np.zeros((tests.n, 3, size, count), complex)
    phi = np.zeros((tests.n, size, count), complex)
    for sl, blocks in surface._cross_rows(tests, tube, m, order=order, threads=threads):

        def apply(start, sources):
            d = sources.shape[1]
            g = blocks[:, :, start : start + d * d].reshape(-1, tube.n, d, d)
            return (g @ sources).sum(axis=1)[:, :-1, :]

        e[sl] = (-1j * surface.ETA * tube.k) * apply(0, v).reshape(-1, 3, size, count)
        phi[sl] = (1j * surface.ETA / tube.k) * apply(v.shape[1] ** 2, q)

    e[:, 0] -= phi / tests.length[:, None, None]
    e[:, 1] += phi / tests.length[:, None, None]
    e[:, :2, 0] += (tests.length * tests.drive / 2)[:, None, None]
    harmonic = np.arange(1, m + 1)[:, None]
    e[:, 2, 1::2] -= harmonic * phi[:, 2::2] / tube.a
    e[:, 2, 2::2] += harmonic * phi[:, 1::2] / tube.a
    return np.moveaxis(e, -1, 0)


def _angles(tube, index, size):
    """Angular parts of the test mass matrices in physical area measure."""
    c = tube.curvature[index]
    if not np.allclose(c, c[0], atol=1e-12, rtol=0):
        raise ValueError("select one constant curvature section")
    phi = 2 * np.pi * np.arange(64) / 64
    h = 1 - tube.a * (c[0, 0] * np.cos(phi) + c[0, 1] * np.sin(phi))
    modes = np.ones((len(phi), size))
    phase = phi[:, None] * np.arange(1, size // 2 + 1)
    modes[:, 1::2] = np.cos(phase)
    modes[:, 2::2] = np.sin(phase)
    return (modes.T * h) @ modes / len(phi), (modes.T / h) @ modes / len(phi)


def project(tube, e, section, level):
    """Area RMS of two projections on fixed physical patches, in V/m."""
    index = np.flatnonzero(tube.section == section)
    if not len(index) or len(index) % level or len(index) < 2 * level:
        raise ValueError("the patch needs at least two complete reference panels")
    x = np.r_[0.0, np.cumsum(tube.length[index])]
    cuts = x[::level]
    span = np.diff(cuts)
    gt, gw = _angles(tube, index, e.shape[-1])

    # Transport the reference hats and pulses to any nested axial refinement.
    values = np.eye(len(cuts))[1:-1]
    nodal = np.stack([np.interp(x, cuts, row) for row in values], axis=1)
    test = np.stack([nodal[:-1], nodal[1:]], axis=1)
    axial = np.einsum("ijk,ijm->km", test, e[index, :2])
    hoop = e[index, 2].reshape(len(span), level, -1).sum(axis=1)

    # Linear mass matrix on the fixed sections, excluding the two end nodes.
    off = np.diag(span[1:-1] / 6, 1)
    mass = np.diag((span[:-1] + span[1:]) / 3) + off + off.T

    def rms(b, space, angle):
        coeff = np.linalg.solve(angle, np.linalg.solve(space, b).T).T
        return np.sqrt(np.vdot(b, coeff).real / cuts[-1])

    return rms(axial, mass, gt), rms(hoop, np.diag(span), gw)


def _split(tube, factors, *, grade=False):
    """Subdivide selected sections of a single open path without changing its shape."""
    counts = np.array([factors.get(i, 1) for i in tube.section])
    index = np.repeat(np.arange(tube.n), counts)
    local = (np.arange(len(index)) - (np.cumsum(counts) - counts)[index]) / counts[index]
    end = local + 1 / counts[index]
    if grade:
        # Cluster test intervals on both sides of a possible charge jump.
        def cubic(u):
            return np.where(u < 0.5, 4 * u**3, 1 - 4 * (1 - u) ** 3)

        local, end = cubic(local), cubic(end)
    frame = tube.frame(index, local)
    nodes = np.arange(len(index) + 1)
    nodes[0] = nodes[-1] = -1
    return geometry.Tube(
        tube.hz,
        tube.a,
        *frame,
        tube.curvature[index],
        tube.length[index] * (end - local),
        tube.drive[index],
        tube.section[index],
        np.stack([nodes[:-1], nodes[1:]], axis=1),
    )


def _restrict(sol, fine):
    """Represent the identical physical surface current on a nested test mesh."""
    tube = sol.tube
    orig = np.bincount(tube.section)
    new = np.bincount(fine.section)
    if len(orig) != len(new) or (new % orig).any():
        raise ValueError("need an integral refinement of each section")
    idx = np.repeat(np.arange(tube.n), (new // orig)[tube.section])
    frac = fine.length / tube.length[idx]
    right = np.cumsum(frac) - idx
    u = np.column_stack((right - frac, right))
    if not np.allclose(tube.frame(idx, u[:, 0])[0], fine.origin, rtol=0, atol=1e-12):
        raise ValueError("test and solve must have the same path")
    u[np.isclose(u, 0, rtol=0, atol=1e-12)] = 0
    u[np.isclose(u, 1, rtol=0, atol=1e-12)] = 1
    axial = (
        sol.axial[idx, 0, None, :] * (1 - u[..., None]) + sol.axial[idx, 1, None, :] * u[..., None]
    )
    axial[:, :, 0] += 4 * u * (1 - u) * sol.bubble[idx, None]
    # A quadratic's coefficient scales with the square of the interval.
    return SimpleNamespace(
        tube=fine, axial=axial, bubble=sol.bubble[idx] * frac**2, hoop=sol.hoop[idx]
    )


PATCHES = {
    "bend": {"incoming": 1, "drive": 3, "elbow": 6, "outgoing": 9},
    "doublet": {"arm": 0, "upper": 4, "line": 8, "lower": 12, "drive": 13},
}
DETAILED = {"bend": (3, 6), "doublet": (4, 12, 13)}
REPEATS = {"upper": (4, 22), "lower": (12, 14), "drive": (13,), "base": (12, 13, 14)}
BANDWIDTH = 4


def _solves(case, radius_mm, order):
    levels = [1, 2, 4] if case == "bend" else [1, 2]
    jobs = [(q, "none", range(4)) for q in levels if order == 8 or q == 2]
    if case == "doublet":
        jobs.extend((2, where, (1, 2)) for where in REPEATS if order == 8 or where == "lower")
    for level, local, modes in jobs:
        tube = getattr(geometry, case)(level=level, radius=radius_mm * 0.001)
        if local != "none":
            tube = _split(tube, {i: 4 for i in REPEATS[local]})
        pairs = surface.integrate(tube, BANDWIDTH, order=order, threads=2)
        for m in modes:
            yield level, local, m, surface.solve(pairs, m=m)
        del pairs


def cases(case, radius_mm, order):
    solves = list(_solves(case, radius_mm, order))
    # The union of all source cuts, including the local variants, is
    # coarser than the observation mesh and serves every candidate.
    q = 4 if case == "bend" else 2
    tube = getattr(geometry, case)(level=q, radius=radius_mm * 0.001)
    factors = {section: 8 // q for section in DETAILED[case]}
    if case == "doublet":
        factors.update({14: 4, 22: 4})
    union = _split(tube, factors)
    largest = 128 if order == 8 else 32
    fine = _split(union, {i: largest // 8 for i in DETAILED[case]}, grade=True)
    fixed = [_restrict(sol, union) for _, _, _, sol in solves]
    fields = moments(fine, fixed, BANDWIDTH, order=order, threads=2)
    for (level, local, m, sol), e in zip(solves, fields, strict=True):
        for region, section in PATCHES[case].items():
            if local != "none" and section not in DETAILED[case]:
                continue
            scale = largest if section in DETAILED[case] else q
            for test in (1, 8, 16, 32, 64, 128):
                if test > scale:
                    continue
                axial, hoop = project(fine, e, section, scale // test)
                yield dict(
                    case=case,
                    radius_mm=radius_mm,
                    level=level,
                    local=local,
                    panels=sol.tube.n,
                    order=order,
                    m=m,
                    test_m=BANDWIDTH,
                    test_level=test,
                    patch=region,
                    length_m=fine.length[fine.section == section].sum(),
                    r_ohm=sol.z.real,
                    x_ohm=sol.z.imag,
                    axial_v_m=axial,
                    hoop_v_m=hoop,
                    combined_v_m=np.hypot(axial, hoop),
                )


def log_scale(sol):
    """RMS over each interior ring of the log coefficient of the axial field."""
    tube = sol.tube
    count = sol.axial.shape[-1]
    _, q = _source(tube, sol, count)
    phi = 2 * np.pi * np.arange(64) / 64
    angles = phi[:, None] * np.arange(1, count // 2 + 1)
    modes = np.ones((len(phi), count))
    modes[:, 1::2], modes[:, 2::2] = np.cos(angles), np.sin(angles)
    h = 1 - tube.a * tube.curvature @ np.stack((np.cos(phi), np.sin(phi)))
    mean = q[:, :-1] @ modes.T
    bubble = q[:, -1:]
    left = (mean + bubble) / h
    right = (mean - bubble) / h
    # At cut j compare the outgoing limit in j to the incoming limit in j-1.
    delta = (left[1:] - right[:-1]) / (2 * np.pi * tube.a)
    return (surface.ETA / (2 * np.pi * tube.k)) * np.sqrt(np.mean(abs(delta) ** 2, axis=1))


def jumps():
    for order in (8, 12):
        for local in ("none", *REPEATS):
            tube = geometry.doublet(2)
            if local != "none":
                tube = _split(tube, {i: 4 for i in REPEATS[local]})
            pairs = surface.integrate(tube, BANDWIDTH, order=order, threads=2)
            sol = surface.solve(pairs, m=1)
            del pairs
            ring = log_scale(sol)
            for patch in ("upper", "lower", "drive"):
                idx = np.flatnonzero(tube.section == PATCHES["doublet"][patch])
                scales = ring[idx[0] - 1 : idx[-1] + 1]
                yield dict(
                    case="doublet",
                    radius_mm=10,
                    level=2,
                    local=local,
                    panels=tube.n,
                    order=order,
                    m=1,
                    patch=patch,
                    patch_panels=len(idx),
                    start_v_m=scales[0],
                    end_v_m=scales[-1],
                    max_interior_v_m=scales[1:-1].max(),
                )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jumps", action="store_true", help="logarithmic field coefficients")
    args = parser.parse_args()
    writer = None
    rows = (
        jumps()
        if args.jumps
        else (
            row
            for case, r in (("bend", 10), ("bend", 2), ("doublet", 10))
            for order in (8, 12)
            for row in cases(case, r, order)
        )
    )
    for row in rows:
        if writer is None:
            writer = csv.DictWriter(sys.stdout, fieldnames=row, lineterminator="\n")
            writer.writeheader()
        writer.writerow(row)


if __name__ == "__main__":
    main()
