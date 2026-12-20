"""Move an 80 mm dielectric block to add 4.50 ohms of feed reactance.

Run with a C++17 compiler on Linux or macOS. The calculation uses the
one-metre free-space wavelength fixture from the surface reference study.
"""

import torch

from necneo import Modern
from necneo.solvers.joint import cube, dipole, sheet

FREQUENCY_HZ = 299_792_458
CENTER = (-0.075, 0.025, 0.155)
TARGET_OHM = 4.50


def antenna():
    feed = dipole((0, 0, -0.25), (0, 0, 0.25), radius=0.001, span=0.5 / 21)
    reflector = sheet((-0.15, 0, 0), side=0.5, cells=12)
    block = cube(CENTER, side=0.08, divisions=4)
    solver = Modern()
    settings = dict(frequency_hz=FREQUENCY_HZ, sheets=(reflector,))
    air = solver.solve_surfaces(feed, **settings)
    loaded = solver.prepare_surfaces(feed, solid=block, **settings)
    return air.impedance, loaded


def steps():
    bare_impedance, system = antenna()
    mm = 0.0
    for _ in range(8):
        position = torch.tensor(mm, dtype=torch.float64, requires_grad=True)
        # The dipole and reflector stay put. Positive x moves the cube toward the wire.
        shifts = [(0, 0, 0), (0, 0, 0), (position / 1000, 0, 0)]
        result = system.solve(epsilon_r=2.0, shifts=shifts)
        added = (result.impedance - bare_impedance).imag
        (slope,) = torch.autograd.grad(added, position)
        yield mm, added.item(), slope.item()

        error = TARGET_OHM - added.item()
        if abs(error) < 0.001:
            return
        if not slope.item() > 0:
            raise ArithmeticError("expected increasing reactance along this path")
        mm = max(0.0, min(10.0, mm + error / slope.item()))
    raise ArithmeticError("placement did not converge within the available travel")


if __name__ == "__main__":
    torch.set_num_threads(1)
    print("Travel (mm)   Added X (ohms)   Slope (ohms/mm)")
    for position, reactance, derivative in steps():
        print(f"{position:11.5f}   {reactance:14.6f}   {derivative:15.6f}", flush=True)
