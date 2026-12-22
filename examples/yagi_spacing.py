"""Would 1 cm more spacing help a three-element Yagi at 300 MHz?"""

import torch

from antsolve import DefaultSolver
from antsolve.design import Point, Voltage, mesh_for, wire

COUNTS = {"reflector": (21,), "lower": (10,), "upper": (10,), "director": (21,)}


def yagi(spacing):
    # The driven element stays at x = 0. Both passive elements move.
    a, b = Point(0, 0, -0.01), Point(0, 0, 0.01)
    wires = {
        "reflector": wire(Point(-spacing, 0, -0.26), Point(-spacing, 0, 0.26), radius=0.001),
        "lower": wire(Point(0, 0, -0.245), a, radius=0.001),
        "upper": wire(b, Point(0, 0, 0.245), radius=0.001),
        "director": wire(Point(spacing, 0, -0.225), Point(spacing, 0, 0.225), radius=0.001),
    }
    return wires, Voltage(minus=a, plus=b)


def main():
    solver = DefaultSolver()
    spacing = torch.tensor(0.20, dtype=torch.float64, requires_grad=True)
    mesh = mesh_for(*yagi(spacing), counts=COUNTS)

    def gains_db(distance):
        station = solver.solve(*yagi(distance), frequency_hz=300e6, mesh=mesh)
        # The director is along +x. Sample that direction and its opposite.
        gains = station.gain(azimuth_deg=[0, 180], elevation_deg=0)
        return 10 * gains.log10()

    front, back = gains_db(spacing)
    (slope,) = torch.autograd.grad(front, spacing)
    step = 0.01
    wider_front, wider_back = gains_db(spacing.detach() + step)

    print(f"Forward gain at 20 cm spacing {front.item():.3f} dBi")
    print(f"Predicted change for 1 cm more {step * slope.item():+.3f} dB")
    print(f"Recomputed change {(wider_front - front).item():+.3f} dB")
    print(f"Front-to-back ratio at 20 cm {(front - back).item():.2f} dB")
    print(f"Front-to-back ratio at 21 cm {(wider_front - wider_back).item():.2f} dB")


if __name__ == "__main__":
    main()
