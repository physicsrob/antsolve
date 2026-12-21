"""Measure the omitted end-charge contribution on the routed metal meshes."""

from argparse import ArgumentParser
from unittest.mock import patch

import numpy as np
import torch

from necneo import Modern
from necneo.solvers.joint import Jacket, Port, TubePath, _jacket, _polarization, _shell

from ..axial.check import GRIDS, HERE, REFERENCE, read, stationary
from ..axial.routed import CASES, EPS, MESHES, make_port
from .coulomb import gram
from .flux import cuts, flux

RIMS = {"rims": (48, 24, 10), "finer": (72, 36, 12)}


def port_mesh(name, mesh):
    """Add finer grading at the two open ends and on both sides of each drive edge."""
    length, span, _, a, _ = CASES[name]
    if mesh in MESHES:
        n, parts, order = MESHES[mesh]
        return make_port(length, span, a, n, parts), order
    n, parts, order = RIMS[mesh]
    power = 5 if name == "long" else 4
    run = (length - span) / 4
    path = TubePath((0, 0, -length / 2), (0, 0, 1))
    path.line(run, n, grading=power).line(run, n, grading=-power)
    path.line(span / 2, parts // 2, grading=2).line(span / 2, parts // 2, grading=-2)
    path.line(run, n, grading=power).line(run, n, grading=-power)
    tube = path.tube(a, m=0)
    return Port(tube, np.isin(tube.section, [2, 3]).astype(float) / span), order


def solve(problem, b, eps, g, trace, metric):
    """Change only the space of static bound charges and its material energy."""
    with (
        patch.object(_jacket, "_gram", return_value=torch.from_numpy(g)),
        patch.object(_polarization, "trace", return_value=torch.from_numpy(trace)),
        patch.object(_polarization, "material", return_value=torch.from_numpy(metric)),
    ):
        state = problem.solve(jacket=Jacket(b, eps))
    z = state.impedance.item()
    heat = state.jacket_losses[0].item()
    accepted = state.accepted_power.item()
    radiation = state.radiated_power(order=10).item()
    np.testing.assert_allclose(heat + radiation, accepted, rtol=1e-7)
    return z, heat, 2 * abs(z) ** 2 * np.array([radiation, heat])


def driven(name, mesh, radial, order, case="lossy", routed=False):
    _, _, hz, a, b = CASES[name]
    port, q = port_mesh(name, mesh)
    tube = port.surface
    problem = Modern().prepare_surfaces(port, frequency_hz=hz, order=q)
    bare = problem.solve().impedance.item()
    ref = read(HERE / f"{name}.csv", GRIDS[name])[REFERENCE[name]]
    exact = stationary(ref[case]) - stationary(ref["bare"])
    print(f"{name} {tube.panels} panels {case}, bare {bare:.9f} Ω, target ΔZ {exact:.9f} Ω")
    if routed:
        standard = problem.solve(jacket=Jacket(b, EPS[case])).impedance.item()
        print(f"  routed Z {standard:.9f} Ω, shift error {1000 * (standard - bare - exact):.6f} mΩ")
        # Reuse the unchanged cylinder interactions cached by this solve.
        ((_, cylinders),) = problem._jacket_grams.values()
    else:
        cylinders = _shell.gram(tube, b, order=q)
    for count in radial:
        x = cuts(b / a, count)
        metric, trace, blocked = flux(tube, x)
        g = gram(tube, x, cylinders, order)
        off, heat0, r0 = solve(
            problem, b, EPS[case], g, trace[:, blocked], metric[np.ix_(blocked, blocked)]
        )
        on, heat, r = solve(problem, b, EPS[case], g, trace, metric)
        error = 1000 * (off - bare - exact)
        change = 1000 * (on - off)
        if routed:
            print(f"  refine radial {1000 * (off - standard):.6f} mΩ")
        radiation, loss = 1000 * (r - r0)
        np.testing.assert_allclose(change.real, radiation + loss, atol=1e-3)
        print(
            f"  {2 * count:3} radial, order {order}, blocked error {error:.6f} mΩ, "
            f"caps {change:.6f} mΩ, full error {error + change:.6f} mΩ, Z {on:.9f} Ω"
            f", ΔR radiation {radiation:.6f} mΩ, loss {loss:.6f} mΩ",
            end="",
        )
        if case == "lossy":
            watts = ref[case]["heat_W"]
            print(
                f", heat error (%) {100 * (heat0 / watts - 1):+.7f} → {100 * (heat / watts - 1):+.7f}",
                end="",
            )
        print(flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("cases", choices=CASES, nargs="+")
    parser.add_argument(
        "--mesh", choices=MESHES | RIMS, nargs="+", default=["fine", "edge", "close"]
    )
    parser.add_argument("--radial", nargs="+", type=int, default=[8, 16])
    parser.add_argument("--order", type=int, default=16)
    parser.add_argument("--lossless", action="store_true")
    parser.add_argument("--routed", action="store_true")
    args = parser.parse_args()
    torch.set_num_threads(1)
    for name in args.cases:
        for mesh in args.mesh:
            case = "lossless" if args.lossless else "lossy"
            driven(name, mesh, args.radial, args.order, case, args.routed)
