"""How much does the second dielectric block detune a dipole with a reflector?

Keep the metal and drive fixed across four configurations. Use --refine
for the discretization compared with the independent volume calculation.
"""

from argparse import ArgumentParser

import torch

from antsolve import DefaultSolver
from antsolve.solvers.joint import cube, dipole, sheet

EPSILON = (2 - 0.2j, 3 - 0.1j)


def antenna(*, refine=False):
    # Reproduce the faceted dipole in the reference experiment.
    feed = dipole(
        (0, 0, -0.25),
        (0, 0, 0.25),
        radius=0.001,
        span=0.5 / 21,
        around=12 if refine else 8,
        level=2 if refine else 1,
    )
    reflector = sheet((-0.15, 0, 0), side=0.50, cells=20 if refine else 12)
    blocks = tuple(
        cube((-0.075, 0.025, z), side=0.08, divisions=6 if refine else 4) for z in (0.155, 0.055)
    )
    return DefaultSolver().prepare_surfaces(
        feed, frequency_hz=299_792_458, passive_metals=(reflector,), solids=blocks
    )


def measure(system):
    bare = system.without_solid().solve()
    a = system.without_solid(1).solve(epsilon_r=EPSILON[0])
    b = system.without_solid(0).solve(epsilon_r=EPSILON[1])
    both = system.solve(epsilon_r=EPSILON)
    return b.impedance - bare.impedance, both.impedance - a.impedance, both


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--refine", action="store_true")
    args = cli.parse_args()
    torch.set_num_threads(1)
    alone, added, state = measure(antenna(refine=args.refine))
    heat_a, heat_b = 1e6 * state.absorbed_powers(order=10)
    print(f"Add B alone       {alone.item():.5f} Ω")
    print(f"Add B beside A    {added.item():.5f} Ω")
    print(f"Interaction       {(added - alone).item():.5f} Ω")
    print(f"Heat at 1 V peak  {heat_a:.4f} µW in A, {heat_b:.4f} µW in B")
