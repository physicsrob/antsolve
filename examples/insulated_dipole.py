"""How much does a finite insulating jacket detune a half-metre dipole?

Two straight rods, a 2 mm air gap and one specified circular source.
The jacket touches the metal, leaving 2 mm bare on each side of the
gap and 5 mm bare at each tip. All dimensions below are in metres.
"""

from argparse import ArgumentParser

import torch

from antsolve import DefaultSolver
from antsolve.solvers.axial import AirGap, Jacket


def dipole(epsilon_r=None, *, level=1, voltage=1.0):
    layer = None
    if epsilon_r is not None:
        layer = Jacket(outer_radius=0.0015, epsilon_r=epsilon_r, start=0.003, end=0.245)
    return DefaultSolver().solve_dipole(
        length=0.5,
        radius=0.001,
        frequency_hz=285e6,
        feed=AirGap(width=0.002, source_radius=0.0005),
        jacket=layer,
        level=level,
        voltage=voltage,
    )


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument(
        "--level", type=int, default=1, choices=(1, 2, 3), help="mesh refinement level"
    )
    args = cli.parse_args()
    torch.set_num_threads(1)
    bare = dipole(level=args.level)
    er = torch.tensor(2.3, dtype=torch.float64, requires_grad=True)
    insulated = dipole(er - 0.05j, level=args.level)
    (slope,) = torch.autograd.grad(insulated.impedance.imag, er)
    with torch.no_grad():
        heat = insulated.absorbed_power()
        air = insulated.radiated_power()
        accepted = insulated.accepted_power
        imbalance = (air + heat - accepted) / accepted
    print(f"Bare impedance        {bare.impedance.item():.4f} Ω")
    print(f"Insulated impedance   {insulated.impedance.item():.4f} Ω")
    print(f"Change                {(insulated.impedance - bare.impedance).item():.4f} Ω")
    print(f"Reactance slope       {slope.item():+.4f} Ω per unit of relative permittivity")
    print(f"Jacket heat           {1000 * heat.item() / accepted.item():.4f} mW per accepted watt")
    print(f"Power imbalance       {abs(imbalance.item()):.4%}")
