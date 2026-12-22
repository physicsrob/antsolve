"""Fixed-voltage soil predictions and height and clearance derivatives.

Use one reflection assembly per pair of configurations. Restrict the
matrix to the driven antenna alone for the bare measurement. A separate
public-interface run checks the restriction and the slope contractions.
"""

from argparse import ArgumentParser
from contextlib import nullcontext
from dataclasses import dataclass
from math import pi, sqrt
from pathlib import Path
from time import monotonic
from unittest.mock import patch

import numpy as np
import torch

from examples.feeder_clearance import doublet, support
from antsolve import DefaultSolver
from antsolve.design import Soil
from antsolve.solvers.joint import _equivalent, _ground_modes, _sky, _spectrum, mixed
from antsolve.solvers.joint._system import Operators
from antsolve.solvers.joint.types import ETA
from ..assembly.records import cache, complex_columns, far, save
from ..assembly.site import GRIDS, Grid

EARTH = Soil(13, 0.005)
GAP = 0.05
FREQ = 7.1e6


@dataclass(frozen=True)
class Rule:
    grid: Grid = Grid()
    reflect: int = 10
    power: int = 10
    projection: int = 0

    def model(self, ground):
        g = self.grid
        return DefaultSolver().prepare_surfaces(
            doublet(g.level, m=g.wire_m),
            frequency_hz=FREQ,
            passive_metals=(support(GAP, m=g.support_m, panels=g.panels),),
            order=g.order,
            mutual_order=g.mutual,
            ground=ground,
            ground_order=self.reflect,
            limit_bytes=8 * 2**30,
        )


RULES = {
    "survey": Rule(GRIDS["survey"], 8, 8),
    "example": Rule(GRIDS["survey"]),
    "fine": Rule(),
    "spectrum": Rule(reflect=14),
    "power": Rule(power=14),
    "projection": Rule(projection=4),
    **{
        tag: Rule(GRIDS[tag])
        for tag in (
            "wire_axial",
            "wire_finer",
            "wire_angular",
            "support_axial",
            "support_finer",
            "support_angular",
            "support_modes",
            "quadrature",
        )
    },
}


def reflection_slopes(states, order):
    """Contract both reflected derivatives before assembling an additional matrix.

    dZ = Z² Jᵀ dA J at 1 V. A common height changes both phases by
    -jk mu dz. Moving only the support along y changes its source phase
    by +jk u d_y dy. Reciprocity doubles the source-only contribution.
    """
    _, loaded = states
    bodies = tuple(c.surface for c in loaded.currents)
    shifts = np.stack([c.shift.numpy() for c in loaded.currents])
    k = loaded.k
    height = np.zeros(2, complex)
    gap = 0j
    if loaded._earth is None:
        return height, gap
    eps = loaded._earth.eps
    currents = [state.currents[0].j.numpy() for state in states]
    passive = loaded.currents[1]
    magnetic = passive.m is not None
    source = torch.cat((passive.j, passive.m)) if magnetic else passive.j
    for b in _spectrum.batches(bodies, k, eps, shifts, order):
        wire = _ground_modes.transform(bodies[0], k, shifts[0], b, order)
        bare, total = (wire @ np.stack(currents, axis=-1)).transpose(2, 0, 1)
        del wire
        block = _ground_modes.transform(bodies[1], k, shifts[1], b, order)
        other = (_equivalent.downward(block) if magnetic else block) @ source.numpy()
        del block
        total += other
        v = np.stack((bare, total))
        r, _ = _spectrum.fresnel(eps, b.mu)
        scale = (ETA * k * k / (4 * pi)) * (1j if b.evanescent else 1.0)
        coefficients = scale * (b.weights[:, None] * r) * [-1, 1]
        receiver = v[:, b.opposite, :] * coefficients
        height += -2j * k * ((receiver * v).sum(-1) @ b.mu)
        gap += 2j * k * ((receiver[1] * other).sum(-1) @ (b.u * b.d[:, 1]))
    return height, gap


def direct_slope(state, order):
    a, b = state.currents
    test = b.j if b.m is None else torch.cat((b.j, -b.m))
    jac = mixed.mutual(
        b.surface,
        a.surface,
        state.k,
        (b.shift - a.shift).numpy(),
        order=order,
        derivative=True,
        dielectric=b.m is not None,
    )
    return 2 * (test @ torch.from_numpy(jac[1]) @ a.j).item()


def solve(system, lift):
    """Reuse the very same driven self block in the absence of the support."""
    voltage = torch.tensor(1.0, dtype=torch.complex128)
    shift = torch.tensor([0.0, 0.0, lift], dtype=torch.float64)
    moves = (shift, shift)
    ops = system._operators(moves, ())
    bare = system.without_passive_metals()
    states = []
    for model, op, shifts in (
        (bare, Operators(ops.diagonal[:1], {}, 0), moves[:1]),
        (system, ops, moves),
    ):
        rhs = model._excitation(shifts, voltage, None)
        parts, _, residual = op.solve(rhs)
        states.append(model._result(shifts, voltage, None, parts, None, residual))
    tx0, tx = states
    incident = ops.lower[1, 0] @ tx0.currents[0].j
    reaction = tx0.impedance * tx.impedance * (tx.currents[1].j @ incident)
    check = abs(tx.impedance - tx0.impedance - reaction).item()
    return states, check


def observe(label, rule, support, state, lift, check, height, slope):
    z = state.impedance.item()
    if state._earth is None:
        sky, prop, evan = _sky.powers(state.currents, state.k, 1 + 0j, rule.power)
    else:
        power = state.power_split(order=rule.power)
        sky, prop, evan = power.radiated, power.ground_propagating, power.ground_evanescent
    p, q = far(state)
    accepted = state.accepted_power.item()
    residual = (sky + prop + evan).item() / accepted - 1
    return dict(
        grid=label,
        medium="free" if state._earth is None else "soil",
        support=int(support),
        lift_m=lift,
        **complex_columns("Z", z),
        **complex_columns("height", height * z**2),
        **complex_columns("slope", slope * z**2),
        **complex_columns("Fp", p),
        **complex_columns("Fq", q),
        **complex_columns("Fp1", p / sqrt(accepted)),
        **complex_columns("Fq1", q / sqrt(accepted)),
        accepted_w=accepted,
        sky_w=sky.item(),
        prop_w=prop.item(),
        evan_w=evan.item(),
        imbalance=residual,
        residual=state.relative_residual,
        reaction_error=check,
    )


def public_check(model, lift, rows):
    """Test two full complex impedance gradients on the pilot."""
    for index, row in enumerate(rows):
        system = model if index else model.without_passive_metals()
        variables = torch.tensor([lift, 0.0], dtype=torch.float64, requires_grad=True)
        h, d = variables
        v = ((0, 0, h), (0, d, h))[: index + 1]
        tx = system.solve(shifts=v)

        def get(name):
            return complex(row[name + "_re"], row[name + "_im"])

        np.testing.assert_allclose(tx.impedance.item(), get("Z"), rtol=1e-8)
        (re,) = torch.autograd.grad(tx.impedance.real, variables, retain_graph=True)
        (im,) = torch.autograd.grad(tx.impedance.imag, variables)
        observed = (re + 1j * im).numpy()
        expected = np.array([get("height"), get("slope")])
        np.testing.assert_allclose(observed, expected, rtol=2e-6, atol=1e-7)
        print("public solve and gradients", index, abs(observed - expected), flush=True)


def measure(label, rule, medium, lift, controls, *, vary_power=False):
    system = rule.model(EARTH if medium == "soil" else None)
    start = monotonic()
    if system._earth is not None:
        size = _spectrum.counts(
            system._bodies,
            system._k,
            system._earth.eps,
            np.array([[0.0, 0.0, lift]] * 2),
            rule.reflect,
        )
    else:
        size = None
    print(label, medium, lift, system.unknowns, "unknowns, spectrum", size, flush=True)
    transform = _ground_modes.transform

    def refined(body, k, shift, batch, order):
        return transform(body, k, shift, batch, order + rule.projection)

    context = (
        patch.object(_ground_modes, "transform", refined) if rule.projection else nullcontext()
    )
    with context:
        states, check = solve(system, lift)

        def log(key):
            print(f"  {key} {monotonic() - start:.2f}s", flush=True)

        log("solve")
        height, gap = reflection_slopes(states, rule.reflect)
        gap += direct_slope(states[1], rule.grid.mutual)
        log("slopes")

        def sample(name, options):
            return [
                observe(name, options, i, state, lift, check, height[i], gap if i else 0.0)
                for i, state in enumerate(states)
            ]

        rows = sample(label, rule)
        second = sample("power", RULES["power"]) if vary_power else None
        log("power")
        print(
            "  Z",
            [s.impedance.item() for s in states],
            "balance",
            [row["imbalance"] for row in rows],
            "reaction",
            check,
            flush=True,
        )
        if controls:
            public_check(system, lift, rows)
            log("public")
        return rows, second


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("labels", nargs="+", choices=RULES)
    cli.add_argument("--cache", type=Path)
    cli.add_argument("--out", type=Path, default=Path(__file__).with_name("soil"))
    cli.add_argument(
        "--where", nargs="+", choices=("free", "nominal", "lifted"), default=("nominal",)
    )
    cli.add_argument("--controls", action="store_true")
    cli.add_argument(
        "--vary-power", action="store_true", help="also integrate the fine currents at order 14"
    )
    args = cli.parse_args()
    torch.set_num_threads(1)
    with cache(args.cache):
        for label in args.labels:
            for where in args.where:
                rule = RULES[label]
                rows, second = measure(
                    label,
                    rule,
                    "free" if where == "free" else "soil",
                    1.25 if where == "lifted" else 0.0,
                    args.controls,
                    vary_power=args.vary_power and label == "fine",
                )
                save(args.out / (where + "_" + label + ".csv"), rows)
                if second is not None:
                    save(args.out / (where + "_power.csv"), second)


if __name__ == "__main__":
    main()
