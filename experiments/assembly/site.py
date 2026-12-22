"""Measure the support response of a continuous, ladder-line-fed doublet.

The exploratory clearance sweep and the fixed comparison points are
separate. The upper support end stays open and one metre below the arms.
"""

from argparse import ArgumentParser
from dataclasses import asdict, dataclass, replace
from math import sqrt
from pathlib import Path
from time import monotonic

import numpy as np
import torch
from torch.autograd import forward_ad as ad

from examples.feeder_clearance import doublet, support
from antsolve import DefaultSolver
from antsolve.solvers.joint import mixed, ring_current
from antsolve.solvers.joint.types import ETA

from .records import ZERO, cache, complex_columns, far, save

HZ = 7.1e6
CU = 58e6
CLOSE = 0.05
FARTHER = 0.0525


@dataclass(frozen=True)
class Grid:
    level: int = 2
    wire_m: int = 2
    panels: int = 40
    support_m: int = 2
    order: int = 10
    mutual: int = 7


GRIDS = {
    "survey": Grid(1, 1, 24, 1, 8, 6),
    "fine": Grid(),
    "wire_axial": replace(Grid(), level=1),
    "wire_finer": replace(Grid(), level=3),
    "wire_angular": replace(Grid(), wire_m=1),
    "support_axial": replace(Grid(), panels=28),
    "support_finer": replace(Grid(), panels=64),
    "support_angular": replace(Grid(), support_m=1),
    "support_modes": replace(Grid(), support_m=3),
    "quadrature": replace(Grid(), order=8, mutual=6),
}


def prepare(g, metal, *, exchange=0, loaded=False):
    wire = doublet(g.level, m=g.wire_m, exchange=exchange)
    mast = (support(CLOSE, m=g.support_m, panels=g.panels),) if loaded else ()
    sigma = None if metal == "pec" else (CU,) * (1 + len(mast))
    return DefaultSolver().prepare_surfaces(
        wire,
        frequency_hz=HZ,
        passive_metals=mast,
        conductivity=sigma,
        order=g.order,
        mutual_order=g.mutual,
        limit_bytes=8 * 2**30,
    )


def leg(body, positive, z=8.0):
    """Signed ring integral through the horizontal plane, positive upwards."""
    t = body.surface
    dz = t.tangent[:, 2]
    u = (z - t.origin[:, 2]) / np.where(abs(dz) > 0.99, t.length * dz, 1.0)
    index = np.flatnonzero(
        (abs(dz) > 0.99) & ((t.origin[:, 1] > 0) == positive) & (u >= -1e-9) & (u <= 1 + 1e-9)
    )
    if not len(index):
        raise ValueError("missing feeder cross section")
    i = index[0]
    return (ring_current(body, i, np.clip(u[i], 0, 1)) * dz[i]).item()


def properties(state):
    plus, minus = [leg(state.currents[0], x) for x in (True, False)]
    work = state.accepted_power.item()
    rad = state.radiated_power(order=10).item()
    a, b = far(state) / sqrt(work)
    values = dict(
        Z=state.impedance.item(),
        Iplus=plus,
        Iminus=minus,
        C=(plus + minus) / 2,
        D=(plus - minus) / 2,
        Fp=a,
        Fq=b,
    )
    heat = state.conductor_losses.tolist()
    return dict(
        **{k: x for key, v in values.items() for k, x in complex_columns(key, v).items()},
        accepted_w=work,
        radiated_w=rad,
        wire_w=heat[0],
        support_w=heat[1] if len(heat) > 1 else 0.0,
        imbalance=(rad + sum(heat) - work) / work,
        residual=state.relative_residual,
    )


def at(system, h, *, slope=False):
    shift = h - CLOSE
    if not slope:
        return system.solve(shifts=(ZERO, (0, shift, 0)))
    with ad.dual_level():
        x = ad.make_dual(
            torch.tensor(shift, dtype=torch.float64), torch.tensor(1.0, dtype=torch.float64)
        )
        tx = system.solve(shifts=(ZERO, (0, x, 0)))
        dz = ad.unpack_dual(tx.impedance).tangent
        if dz is None:
            raise ArithmeticError("lost the support displacement derivative")
        return tx, dz.item()


def change(tx, z0, dz):
    delta = tx.impedance.item() - z0
    return dict(
        **complex_columns("Z0", z0),
        **complex_columns("delta", delta),
        **complex_columns("slope", dz),
        R=abs(delta / z0),
        dR=(delta.conjugate() * dz).real / (abs(z0) * abs(delta)),
    )


def support_point(system, bare, g, h):
    tx, dz = at(system, h, slope=True)
    z0 = bare.impedance.item()
    fp0, fq0 = far(bare) / sqrt(bare.accepted_power.item())
    # Independent check of a small difference. Test the field of
    # the passive object on the original bare receiving current.
    w, m = tx.currents
    coupling = mixed.mutual(
        m.surface,
        w.surface,
        tx.k,
        np.asarray((0.0, h - CLOSE, 0.0)),
        dielectric=False,
        order=g.mutual,
        derivative=False,
    )
    reciprocal = (
        z0 * tx.impedance.item() * (m.j @ (torch.from_numpy(coupling) @ bare.currents[0].j)).item()
    )
    delta = tx.impedance.item() - z0
    row = dict(
        gap_m=h,
        **change(tx, z0, dz),
        **properties(tx),
        **complex_columns("Fp0", fp0),
        **complex_columns("Fq0", fq0),
        reaction_error=abs(reciprocal - delta) / abs(delta),
    )
    return tx, row


def survey(g, metal, path):
    system = prepare(g, metal, loaded=True)
    z0 = prepare(g, metal).solve().impedance.item()
    rows = []
    # Advance from far to near in equal steps of log gap. At both ends
    # and every fourth sample, also measure the slope directly.
    for i, h in enumerate(np.geomspace(2.0, CLOSE, 25)):
        if i % 4 == 0:
            tx, dz = at(system, h, slope=True)
            grad = change(tx, z0, dz)["dR"]
        else:
            tx = at(system, h)
            grad = ""
        delta = tx.impedance.item() - z0
        rows.append(
            dict(
                gap_m=h,
                **complex_columns("Z0", z0),
                **complex_columns("delta", delta),
                R=abs(delta / z0),
                dR=grad,
                residual=tx.relative_residual,
            )
        )
        save(path, rows)
    print("largest sampled fractional change", max(r["R"] for r in rows), flush=True)
    for a, b in zip(rows, rows[1:]):
        if (a["R"] - 0.05) * (b["R"] - 0.05) <= 0:
            print("bracket", b["gap_m"], a["gap_m"])


def patterns(bare, loaded):
    """Principal cuts in the horizontal plane and down through each feeder axis."""
    angle = np.arange(0, 360, 3)
    t = np.deg2rad(angle)
    u, v = np.cos(t), np.sin(t)
    zero = np.zeros_like(u)
    rows = []
    for key, xyz in (("xy", (u, v, zero)), ("xz", (u, zero, v)), ("yz", (zero, u, v))):
        n = np.column_stack(xyz)
        a, b = [
            state.far_field(n).numpy() / sqrt(state.accepted_power.item())
            for state in (bare, loaded)
        ]
        for deg, x, y in zip(angle, a, b, strict=True):
            rows.append(
                dict(
                    plane=key,
                    angle_deg=deg,
                    bare_gain=2 * np.pi / ETA * np.vdot(x, x).real,
                    loaded_gain=2 * np.pi / ETA * np.vdot(y, y).real,
                    field_change_v=np.linalg.norm(y - x),
                )
            )
    return rows


def trace(state, *, refine=False):
    """Probe the axial and azimuthal PEC condition by approaching from air.

    Avoid voltage spans, material edges and panel seams. Extrapolate from
    pairs of exterior samples. Save both estimates to expose trace error.
    """
    rows = []
    angle = np.arange(12) * np.pi / 6
    radial = np.column_stack((np.cos(angle), np.sin(angle), np.zeros_like(angle)))
    hoop = np.column_stack((-np.sin(angle), np.cos(angle), np.zeros_like(angle)))
    for label, y, a in (
        ("minus", -0.025, 0.001),
        ("plus", 0.025, 0.001),
        ("mast", 0.036 + CLOSE, 0.01),
    ):
        for z in (2.125, 8.125, 13.875):
            factors = 1 + 0.04 * 0.5 ** np.arange(5 if refine else 3)
            points = np.array([0, y, z]) + a * factors[:, None, None] * radial
            e = state.near_field(points.reshape(-1, 3))[0].numpy().reshape(points.shape)
            components = (e[..., 2], np.sum(e * hoop, axis=2))
            row = dict(location=label, z_m=z)
            for key, field in zip(("axial", "hoop"), components, strict=True):
                coarse = 2 * field[1] - field[0]
                fine = 2 * field[2] - field[1]
                row[key + "_Vm"] = np.linalg.norm(fine) / sqrt(len(angle))
                row[key + "_change_Vm"] = np.linalg.norm(fine - coarse) / sqrt(len(angle))
                if refine:
                    # For samples at 4h, 2h and h, the quadratic interpolant
                    # at the boundary has weights 1/3, -2 and 8/3.
                    quad = (field[:-2] - 6 * field[1:-1] + 8 * field[2:]) / 3
                    row[key + "_quad_Vm"] = np.linalg.norm(quad[-1]) / sqrt(len(angle))
                    row[key + "_quad_change_Vm"] = np.linalg.norm(quad[-1] - quad[-2]) / sqrt(
                        len(angle)
                    )
                    row[key + "_correction_Vm"] = np.linalg.norm(quad[-1] - fine) / sqrt(len(angle))
            rows.append(row)
    return rows


def compare(label, metal, path):
    t = monotonic()
    g = GRIDS[label]
    print(metal, g, flush=True)
    if label == "survey":
        survey(g, metal, path)
    else:
        base = dict(metal=metal, grid=label, **asdict(g))
        bare = prepare(g, metal).solve()
        rows = []
        if not label.startswith("support_"):
            exchanges = (0, 1, -1) if metal == "pec" and label != "wire_finer" else (0,)
            for exchange in exchanges:
                tx = bare if exchange == 0 else prepare(g, metal, exchange=exchange).solve()
                rows.append(dict(**base, exchange=exchange, **properties(tx)))
            save(path.with_name(path.stem + "-bare.csv"), rows)
        print("bare", round(monotonic() - t, 2), "s", flush=True)
        system = prepare(g, metal, loaded=True)
        close, point = support_point(system, bare, g, CLOSE)
        rows = [dict(**base, **point)]
        if label == "fine":
            _, point = support_point(system, bare, g, FARTHER)
            rows.append(dict(**base, **point))
        save(path, rows)
        print("loaded", round(monotonic() - t, 2), "s", flush=True)
        if label == "fine":
            save(path.with_name(path.stem + "-cuts.csv"), patterns(bare, close))
        if metal == "pec" and label in ("fine", "wire_axial", "wire_angular"):
            save(path.with_name(path.stem + "-trace.csv"), trace(close))
        if metal == "pec" and label == "wire_finer":
            save(path.with_name(path.stem + "-trace.csv"), trace(close, refine=True))
    print("total", round(monotonic() - t, 2), "s", flush=True)


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("metal", choices=("pec", "copper"))
    p.add_argument("grid", choices=GRIDS)
    p.add_argument("path", type=Path)
    p.add_argument("--cache", type=Path)
    p.add_argument("--trace-only", action="store_true", help="refine the exterior approach alone")
    args = p.parse_args()
    with cache(args.cache):
        if args.trace_only:
            if args.metal != "pec":
                p.error("the local PEC boundary test requires perfect metal")
            system = prepare(GRIDS[args.grid], args.metal, loaded=True)
            save(args.path, trace(system.solve(), refine=True))
        else:
            compare(args.grid, args.metal, args.path)


if __name__ == "__main__":
    main()
