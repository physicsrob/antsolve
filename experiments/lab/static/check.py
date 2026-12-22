"""Independent reference comparisons for the optional vertex-loop correction."""

from argparse import ArgumentParser
import json
from pathlib import Path

import numpy as np
from numpy.linalg import norm, solve

from antsolve.solvers.joint import solid
from antsolve.solvers.joint.types import ETA, K_PER_HZ
from ...field.low.topology import period_currents, torus
from ...field.wall import control, study
from ...field.wall.loops import loops
from ...physics.boundary.reference import mie

SAVED = Path(__file__).with_name("measurements.json")


def pair(z):
    return [z.real, z.imag]


def change(raw, fixed):
    n = len(raw) // 2
    delta = fixed - raw
    return dict(
        work=norm(delta + delta.conj().T),
        magnetic=norm(delta[:n, n:]),
        diagonal=norm(delta[:n, :n]) + norm(delta[n:, n:]),
        reciprocity=norm(fixed[:n, n:] + fixed[n:, :n].T),
    )


def illuminated(order, hz=71_000, refined=False):
    k = hz * K_PER_HZ
    body = (
        study.wall((8, 1, 8), "center")
        if refined
        else solid.box(control.CENTER, control.SIZE, (4, 1, 8))
    )
    v = loops(body)
    b = study.incident(body, k, 14)[:, 0]
    sign = np.repeat([1, -1], body.n)
    # The derivative is holomorphic. Exercise real permittivity slope
    # and change in heat when epsilon = 1 - i*tau at tau=0.
    slope = solid.matrix(body, k, 1, order=order, derivative=True, loop_correction=True)
    raw = solid.matrix(body, k, 1, order=order)
    fixed = solid.matrix(body, k, 1, order=order, loop_correction=True)
    exact, _, heat = control.reference(hz, 256)
    row = dict(
        hz=hz,
        order=order,
        exact=pair(exact),
        heat_reference=heat,
        near=change(raw, fixed),
        doubled_rule=abs(exact / control.reference(hz, 128)[0] - 1),
    )

    def reaction(u):
        return -b @ (sign * u)

    for key, matrix in [("raw", raw), ("fixed", fixed)]:
        q = solve(matrix, b)
        dq = 1j * solve(matrix, slope @ q)
        derivative = q @ (sign * (slope @ q))
        heat_slope = (
            0.5 * np.vdot(dq, b - matrix @ q / 2).real - 0.25 * np.vdot(q, matrix @ dq).real
        )
        row[key] = dict(
            reaction=pair(reaction(q)),
            material=pair(derivative),
            heat=heat_slope,
            residual=norm(matrix @ q - b) / norm(b),
            projected=norm(v.T @ matrix[: body.n, body.n :] @ v),
        )

    # This tests the finite-contrast solve path on both sides of air.
    if order == 8 and not refined:

        def displaced(h):
            z = solid.matrix(body, k, 1 + h, order=order, loop_correction=True)
            return reaction(solve(z, b))

        row["centered"] = [
            dict(step=h, slope=pair((displaced(h) - displaced(-h)) / (2 * h)))
            for h in (0.002, 0.001)
        ]
    return row


def plane(body, k):
    """Test a 1 V/m x-polarized plane wave traveling along +z."""
    u, w = np.polynomial.legendre.leggauss(10)
    x, y = np.meshgrid((1 + u) / 2, (1 + u) / 2, indexing="ij")
    p = np.stack([x, (1 - x) * y, (1 - x) * (1 - y)], axis=-1).reshape(-1, 3) @ body.xyz
    weight = (np.outer(w, w) * (1 - x) / 4).ravel()
    amplitude = np.exp(-1j * k * p[..., 2]) * weight
    basis = p[:, :, None, :2] - body.xyz[:, None, :, :2]
    local = np.einsum("tq,tqbe->tbe", amplitude, basis)
    rhs = np.zeros((body.n, 2), complex)
    np.add.at(rhs, abs(body.mapping) - 1, np.sign(body.mapping)[:, :, None] * local)
    return rhs.T.ravel()


def sphere(ka):
    radius = 0.1
    k, eps = ka / radius, control.EPS
    body = solid.sphere((0, 0, 0), radius, 2, match_volume=True)
    b = plane(body, k)
    sign = np.repeat([1, -1], body.n)
    analyzer = -1j * k * ETA / (4 * np.pi) * np.stack((b.conj(), sign * b))

    def exact(permittivity, order=20):
        return np.asarray(mie(ka, permittivity, nmax=order)[2:]) * radius

    def fd(h):
        return (exact(eps + h) - exact(eps - h)) / (2 * h)

    val, slope = exact(eps), fd(1e-5)
    raw = solid.matrix(body, k, eps)
    fixed = solid.matrix(body, k, eps, loop_correction=True)
    partial = solid.matrix(body, k, eps, derivative=True, loop_correction=True)
    row = dict(
        ka=ka,
        epsilon=pair(eps),
        reference=[pair(z) for z in val],
        material=[pair(z) for z in slope],
        change=change(raw, fixed),
        difference_step=max(abs(fd(1e-4) / slope - 1)),
        difference_order=max(abs(exact(eps, 24) / val - 1)),
    )
    for key, matrix in [("raw", raw), ("fixed", fixed)]:
        u = solve(matrix, b)
        du = solve(matrix, -partial @ u)
        row[key] = dict(
            field=[pair(z) for z in analyzer @ u],
            material=[pair(z) for z in analyzer @ du],
        )
    return row


def handle():
    body, psi = torus()
    k = 1e-7
    v = loops(body)
    h = period_currents(body, psi, v)
    row = {}
    for name, enabled in (("raw", False), ("fixed", True)):
        z = solid.matrix(body, k, 1, order=12, loop_correction=enabled)
        block = z[: body.n, body.n :]
        row[name] = dict(
            global_pair=pair((h.T @ block @ h)[0, 1]),
            local=norm(v.T @ block @ v),
            mixed=norm(v.T @ block @ h),
        )
    return row


CASES = {
    "wall8": (illuminated, 8),
    "wall12": (illuminated, 12),
    "torus": (handle,),
    "small": (sphere, 0.001),
    "ka1": (sphere, 1.0),
    "ka2": (sphere, 2.0),
    "ka3": (sphere, 3.0),
    "refined8": (illuminated, 8, 71_000, True),
    "refined12": (illuminated, 12, 71_000, True),
    "wall50": (illuminated, 12, 50_000_000),
    "wall160": (illuminated, 12, 160_000_000),
}


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("cases", nargs="*")
    parser.add_argument("--write", action="store_true", help="save and resume missing cases")
    parser.add_argument("--refresh", action="store_true", help="replace saved cases")
    args = parser.parse_args()
    write = args.write or args.refresh
    data = json.loads(SAVED.read_text()) if write and SAVED.exists() else {}
    for key in args.cases or CASES:
        if key not in CASES:
            parser.error(f"unknown case {key}")
        if key in data and not args.refresh:
            continue
        fn, *params = CASES[key]
        data[key] = fn(*params)
        print(key, json.dumps(data[key], allow_nan=False), flush=True)
        if write:
            SAVED.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
