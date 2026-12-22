"""Tune five Yagi dimensions for forward realized gain on a 50-ohm line."""

import torch

from antsolve import DefaultSolver, NEC2
from antsolve.design import Point, Voltage, mesh_for, wire

FREQUENCY_HZ = torch.tensor([290, 300, 310], dtype=torch.float64) * 1e6
# Tip-to-tip lengths, then distances from the driven element, all in metres.
NAMES = ("reflector", "driven", "director", "rear gap", "front gap")
START = torch.tensor([0.52, 0.49, 0.45, 0.20, 0.20], dtype=torch.float64)
MAX_CHANGE = torch.tensor([0.055, 0.045, 0.045, 0.10, 0.10], dtype=torch.float64)


def yagi(dimensions):
    reflector, driven, director, rear, front = dimensions.unbind()
    # Vertical elements in free space. Keep the 20 mm feed span fixed.
    a, b = Point(0, 0, -0.01), Point(0, 0, 0.01)

    def passive(x, length):
        return wire(Point(x, 0, -length / 2), Point(x, 0, length / 2), radius=0.001)

    wires = {
        "reflector": passive(-rear, reflector),
        "lower": wire(Point(0, 0, -driven / 2), a, radius=0.001),
        "upper": wire(b, Point(0, 0, driven / 2), radius=0.001),
        "director": passive(front, director),
    }
    return wires, Voltage(minus=a, plus=b)


def cuts(arm):
    # One segment spans the drive, so each element has 2 * arm + 1 segments.
    full = 2 * arm + 1
    counts = {"reflector": (full,), "lower": (arm,), "upper": (arm,), "director": (full,)}
    return mesh_for(*yagi(START), counts=counts)


def realized_gain_db(method, dimensions, mesh):
    station = method.solve(*yagi(dimensions), frequency_hz=FREQUENCY_HZ, mesh=mesh)
    gain = station.gain(azimuth_deg=0, elevation_deg=0)  # +x, toward the director
    z = station.impedance_ohm
    reflection = (z - 50) / (z + 50)
    return 10 * (gain * (1 - reflection.abs().square())).log10()


def optimize(method, mesh):
    # Bound each displacement smoothly. Keep the cuts fixed as the wires move.
    raw = torch.nn.Parameter(torch.zeros_like(START))
    optimizer = torch.optim.LBFGS([raw], max_iter=16, line_search_fn="strong_wolfe")

    def closure():
        optimizer.zero_grad()
        dimensions = START + MAX_CHANGE * raw.tanh()
        loss = -realized_gain_db(method, dimensions, mesh).mean()
        loss.backward()
        return loss

    optimizer.step(closure)
    return START + MAX_CHANGE * raw.detach().tanh()


def main():
    method = DefaultSolver()
    training = cuts(7)
    tuned = optimize(method, training)
    print("Dimension   Initial mm   Tuned mm")
    for name, before, after in zip(NAMES, START, tuned, strict=True):
        print(f"{name:<10} {1000 * before:11.1f} {1000 * after:10.1f}")

    check = cuts(11)
    print("\nForward realized gain (dBi) on a 50-ohm line")
    band = " ".join(f"{hz / 1e6:4g} MHz" for hz in FREQUENCY_HZ)
    print(f"Solver   Segments  Design   {band}     Mean")
    for solver, mesh in ((method, training), (method, check), (NEC2(), check)):
        for label, dimensions in (("initial", START), ("tuned", tuned)):
            gain = realized_gain_db(solver, dimensions, mesh)
            values = " ".join(f"{db:8.2f}" for db in gain)
            print(
                f"{solver.name:<8} {mesh.segment_count:8}  {label:<7} {values} {gain.mean():8.2f}"
            )


if __name__ == "__main__":
    main()
