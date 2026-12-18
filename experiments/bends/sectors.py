"""Compare angular freedom in independent edge and swept-tube trial spaces."""

import argparse
from pathlib import Path

import numpy as np
from scipy import linalg, sparse

from . import facets, fields, geometry, rwg, surface, triangles
from .tables import save


def projection(incidence, around, m):
    """Corresponding edge fluxes on replicated triangles, with consistent signs.

    Only for the regularly divided unbranched strips, with the same diagonal
    everywhere. The same edge appears twice, once from each triangle.
    """
    if 2 * m >= around:
        raise ValueError("angular order aliases on these sides")
    signs = (incidence @ np.arange(1, incidence.shape[1] + 1)).astype(int)
    repeated = signs.reshape(-1, around, 6).transpose(0, 2, 1).reshape(-1, around)
    assigned = np.zeros(incidence.shape[1], bool)
    groups = []
    for row in repeated:
        if not row.any():
            continue
        idx = abs(row) - 1
        if (idx < 0).any() or len(np.unique(idx)) != around:
            raise ValueError("expected an intact ring of corresponding edges")
        if assigned[idx].all():
            continue
        if assigned[idx].any():
            raise ValueError("overlapping groups")
        assigned[idx] = True
        groups.append(row)
    if not assigned.all():
        raise ValueError("ungrouped edge")
    rows = np.stack(groups)
    basis = fields.modes(2 * np.pi * np.arange(around) / around, m)
    n = 2 * m + 1
    values = np.sign(rows)[:, :, None] * basis
    i = np.broadcast_to(abs(rows[:, :, None]) - 1, values.shape)
    j = np.broadcast_to(np.arange(len(rows) * n).reshape(len(rows), 1, n), values.shape)
    return sparse.csr_matrix(
        (values.ravel(), (i.ravel(), j.ravel())), shape=(len(assigned), n * len(rows))
    )


def constrained(mesh, around, m, system):
    k, inc, matrix, rhs = system
    p = projection(inc, around, m)
    a = p.T @ (matrix @ p)
    b = p.T @ rhs
    c = linalg.solve(a, b, assume_a="sym")
    residual = np.linalg.norm(a @ c - b) / np.linalg.norm(b)
    return rwg.Currents(k, 1 / (b @ c), residual, len(c), (inc @ (p @ c)).reshape(-1, 3))


def samples(threads):
    # m=0 replicates the oriented fluxes across all polygon sectors. The
    # cylinder is invariant under this rotation. The bend breaks that symmetry.
    for name, shape, settings in (
        ("straight", facets.straight, [(1, 8), (2, 12)]),
        (
            "bend",
            facets.bend,
            [(1, 8), (2, 8), (4, 8), (2, 12), (3, 12), (4, 12), (4, 16), (4, 20)],
        ),
    ):
        for level, n in settings:
            mesh = shape(level, n)
            system = rwg.equation(mesh, threads=threads)
            for m in (0, 1, 2):
                sol = constrained(mesh, n, m, system)
                yield dict(
                    case=name,
                    level=level,
                    sides=n,
                    m=m,
                    unknowns=sol.unknowns,
                    residual=sol.residual,
                    r_ohm=sol.z.real,
                    x_ohm=sol.z.imag,
                    ratio=triangles.mid_turn(mesh, sol, n)[2] if name == "bend" else "",
                )
            del system


def profiles(threads):
    """Complex current per normalized angle at mid-arc, at 5° steps."""
    for r, m in ((2, 6), (5, 4), (10, 4), (20, 4)):
        shape = geometry.bend(4, radius=r * 0.001)
        pairs = surface.integrate(shape, m, threads=threads)
        for j in (1, 2, m):
            sol = surface.solve(pairs, j)
            coeff, _ = fields.turn(sol)
            for degrees in range(0, 181, 5):
                angle = np.deg2rad(degrees)
                value = fields.modes(angle, j) @ coeff
                yield dict(
                    radius_mm=r,
                    level=4,
                    m=j,
                    phi_deg=degrees,
                    real_a=value.real,
                    imag_a=value.imag,
                    ratio_to_mean=abs(value / coeff[0]),
                )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument("--threads", type=int, default=1)
    args = p.parse_args()
    save(args.out, "profiles", list(profiles(args.threads)))
    save(args.out, "sectors", list(samples(args.threads)))


if __name__ == "__main__":
    main()
