"""Predict the response of two separate dielectric cubes without reading the references.

A transmission and two receive columns provide all four sensitivities.
Use --check on the small fixture to verify this reciprocal shortcut against
the public differentiable solve, including the phase of the moving bodies.
"""

from argparse import ArgumentParser
from dataclasses import dataclass, replace
from math import pi
from pathlib import Path
from time import monotonic

import torch

from antsolve import DefaultSolver
from antsolve.solvers.joint import (
    RoundTube,
    coupling,
    cube,
    dipole,
    mixed,
    round_dipole,
    sheet,
    solid,
)
from antsolve.solvers.joint._system import reverse
from antsolve.solvers.joint.solve import _materials, _translations
from antsolve.solvers.joint.types import ETA

from .records import N, P, Q, ZERO, cache, complex_columns, far, save
from .volume.check import CENTERS, EPS

HZ = 299792458
ONE = torch.tensor(1.0, dtype=torch.complex128)


@dataclass(frozen=True)
class Grid:
    level: int
    sides: int
    modes: int
    plate: int
    cells: int
    order: int = 12
    mutual: int = 6


def grid(case, refinement):
    g = Grid(2, 12, 0, 20, 6) if case == "nominal" else Grid(2, 0, 3, 20, 6)
    # Recheck the metal and integration orders independently at the
    # higher resolution used after the first placement-slope miss.
    if refinement.startswith("refined_"):
        g = replace(g, cells=8)
        refinement = refinement.removeprefix("refined_")
    if refinement == "smoke":
        return Grid(1, 4 if g.sides else 0, 0 if g.sides else 1, 4, 2, 8, 5)
    changes = {
        "fine": {},
        "metal": dict(plate=16, sides=8) if g.sides else dict(plate=16, modes=2),
        "axial": dict(level=3),
        "plate": dict(plate=16),
        "angular": dict(sides=10) if g.sides else dict(modes=2),
        "solid": dict(cells=5),
        "solid7": dict(cells=7),
        "solid8": dict(cells=8),
        "quadrature": dict(order=10, mutual=5),
    }
    return replace(g, **changes[refinement])


def prepare(g, centers):
    wire = ((0, 0, -0.25), (0, 0, 0.25), 0.001, 0.5 / 21)
    if g.sides:
        feed = dipole(*wire, around=g.sides, level=g.level)
    else:
        feed = round_dipole(*wire, m=g.modes, arm=12 * g.level, parts=2 * g.level)
    plate = sheet((-0.15, 0, 0), 0.5, g.plate)
    blocks = tuple(cube(x, 0.08, g.cells) for x in centers)
    return DefaultSolver().prepare_surfaces(
        feed,
        sheets=(plate,),
        solids=blocks,
        frequency_hz=HZ,
        order=g.order,
        mutual_order=g.mutual,
        limit_bytes=12 * 2**30,
    )


def observe(state):
    return torch.cat((state.impedance[None], far(state)))


def components(prefix, values):
    result = {}
    for key, x in zip(("Z", "P", "Q"), values, strict=True):
        result.update(complex_columns(prefix + key, x))
    return result


def slope_rows(system, rhs, parts, tx):
    """Differentiate A x = b by testing -A' x against the reciprocal solutions.

    S negates the magnetic half of each solid. A.T @ S = S @ A. The
    far field is c times the receive excitation tested on S x, so its
    derivative also includes the translated phase of the incident wave.
    """
    k = tx.k
    c = -1j * k * ETA / (4 * pi)
    bodies = system._bodies
    adjoint = []
    for i, part in enumerate(parts):
        if i >= 2:
            j, m = part.chunk(2)
            part = torch.cat((j, -m))
        adjoint.append(part.T)
    # At fixed 1 V, d(1/I) = -Z^2 dI.
    factors = torch.stack(
        (-(tx.impedance**2), tx.impedance.new_tensor(c), tx.impedance.new_tensor(c))
    )
    drive = [x[:, 0] for x in parts]
    translation = []
    material = []
    for i in (2, 3):
        phase = 1j * k * N[0] * (adjoint[i][0] @ rhs[i])
        translation.append(phase)
        derivative = solid.matrix(bodies[i], k, EPS[i - 2], order=system._order, derivative=True)
        material.append(-adjoint[i] @ (torch.from_numpy(derivative) @ drive[i]))
        del derivative
    for i, j in ((2, 0), (2, 1), (3, 0), (3, 1), (3, 2)):
        method = mixed.mutual if isinstance(bodies[j], RoundTube) else coupling.mutual
        options = dict(source_dielectric=True) if j == 2 else {}
        jac = method(
            bodies[i],
            bodies[j],
            k,
            ZERO,
            dielectric=True,
            order=system._mutual_order,
            derivative=True,
            **options,
        )
        forward = torch.from_numpy(jac[0])
        back = reverse(forward, dielectric=True, source_dielectric=j == 2)
        change = adjoint[i] @ (forward @ drive[j]) + adjoint[j] @ (back @ drive[i])
        translation[i - 2] -= change
        if j == 2:
            translation[j - 2] += change
        del forward, back, jac
    return factors * torch.stack((translation[0] + translation[1], translation[1], *material))


def solve_columns(system):
    shifts = _translations(None, 4)
    eps = _materials(EPS, 2)
    system._guard(True, columns=3)
    ops = system._operators(shifts, eps)
    drives = [system._excitation(shifts, ONE, None)]
    drives.extend(system._excitation(shifts, ONE * 0, (N, pol)) for pol in (P, Q))
    rhs = tuple(torch.stack(group, dim=1) for group in zip(*drives, strict=True))
    parts, incident, residual = ops.solve(rhs)
    tx = system._result(shifts, ONE, None, tuple(x[:, 0] for x in parts), incident[:, 0], residual)
    values = observe(tx)
    receive = -1j * tx.k * ETA / (4 * pi) * (system._drives[0][:, 0] @ parts[0][:, 1:])
    reciprocity = (
        torch.linalg.vector_norm(receive - values[1:]) / torch.linalg.vector_norm(values[1:])
    ).item()
    if reciprocity >= 1e-7:
        raise AssertionError(f"receive and transmit fields disagree by {reciprocity:g}")
    slopes = slope_rows(system, rhs, parts, tx)
    # Omit only direct propagation between dielectric boundaries.
    omit = dict(ops.lower)
    omit[3, 2] = torch.zeros_like(omit[3, 2])
    x, _, _ = replace(ops, lower=omit).solve(drives[0])
    omit_z = 1 / (system._drives[0][:, 0] @ x[0])
    return tx, slopes, reciprocity, omit_z


def check_ad(system, expected, slopes):
    def f(x):
        shifts = (ZERO, ZERO, (x[0], 0, 0), (x[0] + x[1], 0, 0))
        result = system.solve(shifts=shifts, epsilon_r=(EPS[0] + x[2], EPS[1] + x[3]))
        return torch.view_as_real(observe(result))

    x = torch.zeros(4, dtype=torch.float64)
    torch.testing.assert_close(torch.view_as_real(expected), f(x))
    autodiff = torch.view_as_complex(torch.func.jacfwd(f)(x).movedim(2, 0).contiguous())
    torch.testing.assert_close(autodiff, slopes, rtol=5e-7, atol=5e-11)
    print("largest relative AD difference", float(((autodiff - slopes) / slopes).abs().max()))


def flux(case, label, g, centers, order):
    """Independent box-integration refinement at the unchanged placement."""
    state = prepare(g, centers).solve(epsilon_r=EPS)
    row = dict(case=case, refinement=label, flux_order=order)
    row.update(components("AB_", observe(state)))
    for tag, center, heat in zip("AB", centers, state.absorbed_powers(order=10), strict=True):
        row[f"heat_{tag}_W"] = heat.item()
        row[f"flux_{tag}_W"] = state.inward_flux(center, 0.051, order=order).item()
    return row


def reversed_blocks(case, label, g, centers):
    """Test material ordering and exterior power on the final mesh in one solve."""
    state = prepare(g, centers[::-1]).solve(epsilon_r=EPS[::-1])
    row = dict(case=case, refinement=label, sequence="BA", **vars(g))
    row.update(components("AB_", observe(state)))
    row.update(feed_W=state.accepted_power.item(), radiated_W=state.radiated_power(order=12).item())
    for tag, center, heat in zip("BA", centers[::-1], state.absorbed_powers(order=10), strict=True):
        row[f"heat_{tag}_W"] = heat.item()
        for q in (24, 32):
            row[f"flux_{tag}_{q}_W"] = state.inward_flux(center, 0.051, order=q).item()
    return row


def measure(case, label, g, centers, *, check=False, extra=False):
    start = monotonic()
    system = prepare(g, centers)
    print(case, label, g, system.unknowns, "unknowns", flush=True)
    tx, slopes, reciprocity, omit_z = solve_columns(system)
    print("AB, reception and slopes", round(monotonic() - start, 2), flush=True)
    air = observe(system.without_solid().solve())
    controls = [system.without_solid(1 - i).solve(epsilon_r=e) for i, e in enumerate(EPS)]
    values = observe(tx)
    feed = tx.accepted_power.item()
    rad = tx.radiated_power(order=12).item()
    heat = tx.absorbed_powers(order=10)
    row = dict(case=case, refinement=label, **vars(g), unknowns=system.unknowns)
    for name, center, eps, state in zip("AB", centers, EPS, controls, strict=True):
        for axis, x in zip("xyz", center, strict=True):
            row[f"{name}_{axis}_m"] = x
        row.update(complex_columns(name + "_eps", eps))
        row.update(complex_columns(name + "_Z", state.impedance))
    row.update(components("air_", air))
    row.update(components("d", values - air))
    row.update(complex_columns("omit_Z", omit_z))
    for key, d in zip(("dx_", "dx_B_", "deps_A_", "deps_B_"), slopes, strict=True):
        row.update(components(key, d))
    row.update(
        feed_W=feed,
        radiated_W=rad,
        heat_A_W=heat[0].item(),
        heat_B_W=heat[1].item(),
        imbalance=(rad + heat.sum().item() - feed) / feed,
        residual=tx.relative_residual,
        reciprocity=reciprocity,
    )
    if check:
        check_ad(system, values, slopes)
    if extra:
        for j, perm in enumerate(((1, EPS[1]), (EPS[0], 1))):
            absent = controls[1 - j]
            visible = system.solve(epsilon_r=perm)
            row.update(
                complex_columns(
                    "air_" + "AB"[j] + "_residual", visible.impedance - absent.impedance
                )
            )
            row["air_" + "AB"[j] + "_heat_W"] = visible.absorbed_powers(order=10)[j].item()
        for j, center in enumerate(centers):
            for q in (10, 16):
                row[f"flux_{'AB'[j]}_{q}_W"] = tx.inward_flux(center, 0.051, order=q).item()
    print("total", round(monotonic() - start, 2), "s", flush=True)
    return row


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("case", choices=("nominal", "reserved"))
    p.add_argument(
        "refinement",
        choices=(
            "smoke",
            "fine",
            "solid",
            "solid7",
            "solid8",
            "refined_metal",
            "refined_axial",
            "refined_quadrature",
            "metal",
            "angular",
            "plate",
            "axial",
            "quadrature",
        ),
    )
    p.add_argument("out", type=Path)
    p.add_argument("--cache", type=Path)
    p.add_argument("--flux", type=int, help="perform just the indicated flux quadrature")
    p.add_argument("--reverse", action="store_true", help="swap the solids and check each flux")
    p.add_argument("--extra", action="store_true", help="transparent-body and flux controls")
    p.add_argument(
        "--check", action="store_true", help="compare all derivatives to forward AD on smoke mesh"
    )
    args = p.parse_args()
    if args.check and args.refinement != "smoke":
        p.error("--check is intended for the small fixture")
    centers = CENTERS[args.case]
    # Use the public geometry when developing the derivative check.
    if args.refinement == "smoke":
        centers = CENTERS["nominal"]
    with cache(args.cache):
        if args.reverse:
            if args.extra or args.check or args.flux:
                p.error("--reverse runs a single solution, without other controls")
            record = reversed_blocks(
                args.case, args.refinement, grid(args.case, args.refinement), centers
            )
            save(args.out, [record])
            return
        if args.flux:
            record = flux(
                args.case, args.refinement, grid(args.case, args.refinement), centers, args.flux
            )
            save(args.out, [record])
            return
        row = measure(
            args.case,
            args.refinement,
            grid(args.case, args.refinement),
            centers,
            check=args.check,
            extra=args.extra,
        )
        save(args.out, [row])


if __name__ == "__main__":
    main()
