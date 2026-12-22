"""Use one ground interaction for the wall, the identical vacuum mesh and the bare feed.

The reflected operator depends on the exterior medium alone. All three solves
use it at exactly the same location. Differentiate by the unconjugated port
reaction, checking the result against the public automatic derivative on the pilot.
"""

from argparse import ArgumentParser
from dataclasses import replace
from pathlib import Path
from time import monotonic

import numpy as np
import torch
from torch.autograd import forward_ad as ad

from examples.feeder_wall import EPS
from antsolve.solvers.joint._system import Operators
from ..assembly.records import cache, complex_columns, save
from ..assembly.site import leg
from .earth import EARTH, direct_slope, reflection_slopes
from .panel import GRIDS, derivative, record


def solve(system):
    voltage = torch.tensor(1.0, dtype=torch.complex128)
    moves = (torch.zeros(3, dtype=torch.float64),) * 2
    eps = torch.tensor(EPS, dtype=torch.complex128)
    ops = system._operators(moves, (eps,))

    def state(model, blocks):
        shifts = moves[: len(blocks.diagonal)]
        rhs = model._excitation(shifts, voltage, None)
        parts, incident, residual = blocks.solve(rhs)
        return model._result(shifts, voltage, None, parts, incident, residual)

    bare = state(system.without_solid(), Operators(ops.diagonal[:1], {}, 0))
    loaded = state(system, ops)
    with ad.dual_level():
        unit = torch.ones_like(eps)
        direct = system._reactions._solid(system._solids[0], ad.make_dual(unit, unit))
        a, da = ad.unpack_dual(direct)
        if da is None:
            raise ArithmeticError("missing material derivative")
    vacuum = state(system, replace(ops, diagonal=(ops.diagonal[0], a + ops.reflected_self[0])))
    c = vacuum.currents[1]
    source = torch.cat((c.j, c.m))
    test = torch.cat((c.j, -c.m))
    born = (vacuum.impedance**2 * (test @ da @ source)).item()
    incident = ops.lower[1, 0] @ bare.currents[0].j
    c = loaded.currents[1]
    reaction = bare.impedance * loaded.impedance * (torch.cat((c.j, -c.m)) @ incident)
    error = abs(loaded.impedance - bare.impedance - reaction).item()
    if not error < 1e-7:
        raise ArithmeticError(f"inconsistent reaction {error:g} ohm")
    return bare, loaded, vacuum, born, error


def powers(split, prefix):
    return {
        prefix + "sky_W": split.radiated.item(),
        prefix + "prop_W": split.ground_propagating.item(),
        prefix + "evan_W": split.ground_evanescent.item(),
    }


def line(state, prefix):
    """Secondary diagnostic at z=8 m. Orient both currents upwards."""
    a, b = [leg(state.currents[0], side, z=8.0) for side in (True, False)]
    return {
        **complex_columns(prefix + "common_A", (a + b) / 2),
        **complex_columns(prefix + "differential_A", (a - b) / 2),
    }


def measure(name, grid, *, reflect, controls, vary_power):
    system = grid.system(ground=EARTH, ground_order=reflect)
    start = monotonic()
    print(name, system.unknowns, "unknowns, ground order", reflect, flush=True)
    bare, loaded, vacuum, born, error = solve(system)
    print(f"  solve {monotonic() - start:.1f}s, reaction error {error:.3g} Ω", flush=True)
    _, gap = reflection_slopes((bare, loaded), reflect)
    slope = loaded.impedance.item() ** 2 * (gap + direct_slope(loaded, grid.mutual))
    if controls:
        check, public = derivative(system, EPS, translate=True)
        np.testing.assert_allclose(check.impedance.item(), loaded.impedance.item(), rtol=1e-9)
        np.testing.assert_allclose(public, slope, rtol=1e-6)
        print(f"  public shift gradient error {abs(public - slope):.3g} Ω/m", flush=True)
    print(f"  derivatives {monotonic() - start:.1f}s", flush=True)
    for order in (10, 14) if vary_power else (10,):
        f, g = bare.power_split(order=order), loaded.power_split(order=order)
        heat = loaded.absorbed_power(order=order)
        tag = name if order == 10 else name + "_power"
        row = record(tag, system, bare, loaded, vacuum, slope, born, g.total, heat)
        row["outgoing_W"] = row.pop("radiated_W")
        row.update(powers(f, "bare_"), **powers(g, ""))
        row.update(line(bare, "bare_"), **line(loaded, ""))
        row.update(
            reaction_error_ohm=error,
            bare_imbalance=(f.total / bare.accepted_power).item() - 1,
            ground_order=reflect,
            power_order=order,
        )
        if controls:
            row["slope_error"] = abs(public / slope - 1)
        print(
            f"  {tag} ΔZ {(loaded.impedance - bare.impedance).item():.8f} Ω, "
            f"dZ/dy {slope:.7f} Ω/m, heat {heat.item() * 1e9:.6g} nW, "
            f"air {(vacuum.impedance - bare.impedance).item():.8f} Ω, "
            f"balance {row['imbalance']:.3g} in {monotonic() - start:.1f}s",
            flush=True,
        )
        yield tag, row


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("labels", choices=GRIDS, nargs="+")
    cli.add_argument("--cache", type=Path)
    cli.add_argument("--out", type=Path, default=Path(__file__).with_name("panel_ground"))
    cli.add_argument("--controls", action="store_true")
    cli.add_argument(
        "--vary-power", action="store_true", help="also integrate the center8 example at order 14"
    )
    cli.add_argument("--spectrum", action="store_true")
    args = cli.parse_args()
    torch.set_num_threads(1)
    with cache(args.cache):
        for label in args.labels:
            for name, row in measure(
                label + ("_spectrum" if args.spectrum else ""),
                GRIDS[label],
                reflect=14 if args.spectrum else 10,
                controls=args.controls,
                vary_power=args.vary_power and label == "center8",
            ):
                save(args.out / (name + ".csv"), [row])


if __name__ == "__main__":
    main()
