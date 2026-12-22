"""What series coil tunes a 40 cm dipole at 300 MHz, and how much power does it lose?"""

from math import pi

from antsolve import DefaultSolver
from antsolve.design import PerfectGround, Point, SeriesLoad, Voltage, mesh_for, optimize_mesh, wire
from antsolve.design.diagnostics import power_balance


def main():
    frequency = 300e6
    solver = DefaultSolver()
    ground = PerfectGround()
    a, b = Point(-0.01, 0, 0.25), Point(0.01, 0, 0.25)
    wires = {
        "left": wire(Point(-0.20, 0, 0.25), a, radius=0.001),
        "right": wire(b, Point(0.20, 0, 0.25), radius=0.001),
    }
    feed = Voltage(minus=a, plus=b)
    mesh = mesh_for(wires, feed, max_length_m=0.02)
    bare = solver.solve(wires, feed, mesh=mesh, frequency_hz=frequency, ground=ground)

    # Cancel the capacitive reactance with +j omega L. Model 2 ohms of winding loss.
    z = bare.impedance_ohm.item()
    inductance = -z.imag / (2 * pi * frequency)
    coil = SeriesLoad(a, b, resistance_ohm=2, inductance_h=inductance)
    print(f"Bare input on {mesh.segment_count} segments {z:.2f} ohm")
    print(f"Series coil {inductance * 1e9:.2f} nH")

    # Hold the coil fixed while challenging both the arm cuts and the drive cuts.
    study = optimize_mesh(
        wires,
        feed,
        loads=[coil],
        solve=solver.solve,
        mesh=mesh,
        ground=ground,
        frequency_hz=frequency,
        directions=[(90, 30)],
        stability=0.01,
        growth="increment",
        max_solves=7,
    )
    if not study.met:
        raise RuntimeError(f"Mesh check unresolved for {study.unresolved}")
    tuned = study.solution
    print(
        f"Loaded input on {study.mesh.segment_count} segments {tuned.impedance_ohm.item():.2f} ohm"
    )
    print(f"Largest change in impedance or linear gain {study.selected.worst:.2%}")

    # A perfect plane absorbs no power. Integrate radiation over the upper hemisphere.
    balance = power_balance(tuned)
    print(f"Accepted {1e3 * balance.accepted_w.item():.4f} mW")
    print(f"Radiated {1e3 * balance.far_w.item():.4f} mW")
    print(f"Coil loss {1e3 * tuned.load_loss_w.item():.4f} mW")
    print(f"Power residual {1e6 * balance.residual_w.item():+.4f} microwatts")


if __name__ == "__main__":
    main()
