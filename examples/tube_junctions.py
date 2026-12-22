"""Measure currents across a telescoping shoulder and a metal junction."""

from argparse import ArgumentParser
from math import pi

from antsolve import DefaultSolver
from antsolve.solvers.joint import junction


def step(level, around):
    width = 0.5 / 21
    profile = junction.TubeProfile(0.002)
    profile.line(10 * width, 12 * level, graded=True)
    profile.line(width, 2 * level, drive=True)
    profile.line(3 * width, 5 * level, graded=True)
    profile.step(0.001, level)
    profile.line(7 * width, 9 * level, graded=True)
    tube = profile.build((0, 0, -0.25), (0, 0, 1), around=around)
    return tube, 300e6, 19 * level, 20 * level


def pin(level, around):
    # Reflect a monopole through a flat PEC plane. Halve its impedance.
    degree = 299.8 / (60 * 360)
    radius = 10.3 * degree
    profile = junction.TubeProfile(radius)
    profile.line(99 * degree, 12 * level, graded=True)
    profile.step(0.003175, 6 * level)
    profile.line(2 * degree, 4 * level, drive=True)
    profile.step(radius, 6 * level)
    profile.line(99 * degree, 12 * level, graded=True)
    tube = profile.build((0, 0, -100 * degree), (0, 0, 1), around=around)
    return tube, 60e6, 22 * level, 28 * level


def measure(case, level, around, order):
    tube, hz, start, stop = case(level, around)
    state = DefaultSolver().solve_surfaces(tube.ports, frequency_hz=hz, order=order)
    z = state.impedance.item() / (2 if case is pin else 1)
    j = tube.current(state.currents[0])
    q = (j[start] - j[stop]) / (2j * pi * hz)
    power = state.radiated_power() / state.accepted_power - 1
    print(
        f"{case.__name__} {level=} {around=} {order=} n={tube.surface.n} {z:.6f} Ω"
        f" shoulder {1e15 * q:.4f} fC, relative power error {power:.3g}",
        flush=True,
    )


def tee(level, around, order):
    lead = junction.TubeProfile(0.002).line(0.008, 2 * level)
    lead.line(0.010, 2 * level, drive=True).line(0.10, 6 * level, graded=True)
    arm = junction.TubeProfile(0.002).line(0.008, 2 * level).step(0.0015, level)
    arm.line(0.010, 2 * level, drive=True).line(0.10, 6 * level, graded=True)
    arms = (((0, 0, 1), lead), ((-1, 0, 0), arm), ((1, 0, 0), arm))
    tube = junction.welded_tubes((0, 0, 0), arms, around=around)
    hz = 600e6
    system = DefaultSolver().prepare_surfaces(tube.ports, frequency_hz=hz, order=order)
    a, b = system.solve_drives(((1, 0, 0), (0, 1, 0)))
    j = [tube.current(a.currents[0], i)[2 * level] for i in range(3)]
    q = -sum(j) / (2j * pi * hz)
    power = a.radiated_power() / a.accepted_power - 1
    print(
        f"tee {level=} {around=} {order=} n={tube.surface.n} {1 / a.current[0]:.6f} Ω"
        f" transfer {1e3 * a.current[1]:.6f} mS, exchange {abs(a.current[1] / b.current[0] - 1):.3g}"
        f" junction {1e15 * q:.4f} fC, relative power error {power:.3g}",
        flush=True,
    )


def vertical(level, around):
    # Open tubes, with arm lengths measured from the faces of the block.
    half = 0.02
    mast = junction.TubeProfile(0.0127).line(0.10, 2 * level, drive=True)
    mast.line(33.5 * 0.3048 - half - 0.10, 12 * level, graded=True)
    radial = junction.TubeProfile(0.000512).line(0.02, 2 * level)
    radial.line(33 * 0.3048 - half - 0.02, 12 * level, graded=True)
    arms = [((0, 0, 1), mast)] + [
        (t, radial) for t in ((1, 0, 0), (0, 1, 0), (-1, 0, 0), (0, -1, 0))
    ]
    return junction.tube_hub((0, 0, 1.2192), 2 * half, arms, around=around, rings=3 * level)


def radials(level, around, order):
    tube = vertical(level, around)
    hz = 7.2e6
    state = DefaultSolver().solve_surfaces(tube.ports, frequency_hz=hz, order=order)
    # Positive current leaves the block, including on the mast.
    cuts = [tube.current(state.currents[0], i) for i in range(5)]
    j = [arm[0] for arm in cuts]
    q = -sum(j) / (2j * pi * hz)
    ratios = [x / j[0] for x in j[1:]]
    mean = sum(ratios) / len(ratios)
    spread = max(abs(x - mean) for x in ratios)
    # Move the cut 20 mm down the wire and normalize to the port current
    # averaged over the drive. The experiment's exact probe offset is unknown.
    amplitude = sum(abs(arm[2 * level] / state.current) for arm in cuts[1:]) / 4
    power = state.radiated_power() / state.accepted_power - 1
    print(
        f"radials {level=} {around=} {order=} n={tube.surface.n} {state.impedance:.6f} Ω"
        f" block {1e15 * q:.4f} fC, mean radial / mast {mean:.6f}, spread {spread:.3g},"
        f" 20 mm out mean |radial / port| {amplitude:.6f},"
        f" relative power error {power:.3g}",
        flush=True,
    )


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("case", choices=("step", "pin", "tee", "radials"))
    cli.add_argument("--level", type=int, default=1)
    cli.add_argument("--around", type=int, default=8)
    cli.add_argument("--order", type=int, default=12)
    args = cli.parse_args()
    if args.case == "tee":
        tee(args.level, args.around, args.order)
    elif args.case == "radials":
        radials(args.level, args.around, args.order)
    else:
        measure(step if args.case == "step" else pin, args.level, args.around, args.order)
