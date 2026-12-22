"""What impedance does the tuner see through a bent two-wire line at 7.1 MHz?"""

from antsolve import DefaultSolver, NEC2
from antsolve.design import Point, Soil, Voltage, mesh_for, wire
from antsolve.design.diagnostics import mesh_change


def pair(x, height, spacing_m):
    return Point(x, -spacing_m / 2, height), Point(x, spacing_m / 2, height)


def layout(arm_m=10.0, spacing_m=0.1):
    """The two conductors run at the same separation from the shack to the arms."""
    a, b = pair(3, 2, spacing_m)
    bend_a, bend_b = pair(3, 11, spacing_m)
    left, right = pair(0, 15, spacing_m)
    wires = {
        "line_a": wire(a, bend_a, left, radius=0.001),
        "line_b": wire(b, bend_b, right, radius=0.001),
        "left": wire(left, Point(-arm_m, -spacing_m / 2, 15), radius=0.001),
        "right": wire(right, Point(arm_m, spacing_m / 2, 15), radius=0.001),
    }
    # The voltage spans the two shack terminals, 2 m above the soil.
    feed = Voltage(minus=a, plus=b)
    soil = Soil(epsilon_r=13, conductivity_s_per_m=0.005)
    return wires, feed, soil


def main():
    wires, feed, soil = layout()
    coarse = mesh_for(wires, feed, max_length_m=1.0)
    fine = coarse.subdivide(wire_factor=2, drive_factor=2)

    print("Solver     Segments      R (ohm)      X (ohm)    Gain (dBi)")
    direction = dict(azimuth_deg=90, elevation_deg=30)
    for solver in (NEC2(), DefaultSolver()):
        solutions = []
        for mesh in (coarse, fine):
            station = solver.solve(wires, feed, mesh=mesh, ground=soil, frequency_hz=7.1e6)
            solutions.append(station)
            z = station.impedance_ohm.item()
            gain_db = 10 * station.gain(**direction).log10().item()
            print(
                f"{solver.name:9} {mesh.segment_count:9} {z.real:12.2f}"
                f" {z.imag:+12.2f} {gain_db:13.2f}"
            )
        change = mesh_change(*solutions, **direction)
        print(f"  Impedance shifted by {abs(change.delta_impedance_ohm.item()):.2f} ohm")


if __name__ == "__main__":
    main()
