"""Trim a 70 cm Yagi for forward realized gain and a 50-ohm match. Keep the boom."""

import torch

from antsolve import NEC2, DefaultSolver
from antsolve.design import Point, Voltage, mesh_for, wire

ORIGINAL_MM = torch.tensor([360, 340, 310], dtype=torch.float64)
SWEEP_MHZ = torch.arange(420, 451, dtype=torch.float64)
TARGET_MHZ = SWEEP_MHZ[::15]  # Optimize at 420, 435 and 450 MHz.


def yagi(lengths_mm):
    # Tip-to-tip dimensions include a 14 mm feed span in the driven element.
    reflector, driven, director = (lengths_mm / 2000).unbind()  # half-lengths in metres
    a, b = Point(0, 0, -0.007), Point(0, 0, 0.007)

    def rod(x, half):
        return wire(Point(x, 0, -half), Point(x, 0, half), radius=0.001)

    wires = {
        "reflector": rod(-0.14, reflector),
        "lower": wire(Point(0, 0, -driven), a, radius=0.001),
        "upper": wire(b, Point(0, 0, driven), radius=0.001),
        "director": rod(0.14, director),
    }
    return wires, Voltage(minus=a, plus=b)


def mesh(arm_segments):
    n = arm_segments
    full = 2 * n + 1  # Include one segment for the feed.
    counts = {"reflector": (full,), "lower": (n,), "upper": (n,), "director": (full,)}
    return mesh_for(*yagi(ORIGINAL_MM), counts=counts)


def response(solver, lengths_mm, cuts, mhz):
    antenna = solver.solve(*yagi(lengths_mm), mesh=cuts, frequency_hz=mhz * 1e6)
    z = antenna.impedance_ohm
    rho = ((z - 50) / (z + 50)).abs()
    swr = (1 + rho) / (1 - rho)
    forward = antenna.gain(azimuth_deg=0, elevation_deg=0)
    realized_dbi = 10 * (forward * (1 - rho.square())).log10()
    return realized_dbi, swr


def trim():
    solver, cuts = DefaultSolver(), mesh(7)
    raw = torch.nn.Parameter(torch.full_like(ORIGINAL_MM, -2.0))
    optimizer = torch.optim.LBFGS([raw], max_iter=30, line_search_fn="strong_wolfe")

    def lengths():
        # Allow up to 40 mm off each tip-to-tip length, split equally between ends.
        return ORIGINAL_MM - 40 * raw.sigmoid()

    def closure():
        optimizer.zero_grad()
        gain_dbi, swr = response(solver, lengths(), cuts, TARGET_MHZ)
        excess = (swr - 1.8).clamp_min(0)
        penalty = 10 * excess.square().sum()
        loss = penalty - gain_dbi.mean()
        loss.backward()
        return loss

    optimizer.step(closure)
    return lengths().detach()


def main():
    tuned = trim().round()
    print("Tip to tip (mm)   Original   Trimmed")
    for name, old, new in zip(("Reflector", "Driven", "Director"), ORIGINAL_MM, tuned, strict=True):
        print(f"{name:<15} {old:10.0f} {new:9.0f}")

    # Check the rounded dimensions with the other solver, a finer mesh and 28 more frequencies.
    print("\nNEC-2 sweep, 420 to 450 MHz in 1 MHz steps, 50 ohms")
    for label, lengths in (("Original", ORIGINAL_MM), ("Trimmed", tuned)):
        gain_dbi, swr = response(NEC2(), lengths, mesh(11), SWEEP_MHZ)
        print(
            f"{label:8}  Worst SWR {swr.max():.2f}:1   Minimum realized gain {gain_dbi.min():.2f} dBi"
        )


if __name__ == "__main__":
    main()
