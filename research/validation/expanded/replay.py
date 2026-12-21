"""Run OpenNEC on the original measured programs and add missing EK controls."""

from argparse import ArgumentParser
from pathlib import Path

from experiments.check_reports import input_rows
from ..paired import medium, wires
from ..paired.native import emit, run
from .engines import check_build, original


def open_batch(onec, decks):
    return "\n".join(original(onec, text) for text in decks)


def extended(build, decks):
    # Select the extended kernel once, before the first source even for a
    # two-segment excitation. Preserve the folded reference on the arrays.
    return run(build, [d.replace("\nEX ", "\nEK 0\nEX ", 1) for d in decks])


def scan(onec, smoke):
    from ..paired import range as site

    for pair in site.pairs():
        yield site.scan(
            pair,
            build=onec,
            mesh="graded",
            extended=False,
            smoke=smoke,
            runner=open_batch,
        )
        if smoke:
            return


def media(onec, smoke):
    for medium_name, name, deck, port in medium.cases("graded"):
        report = original(onec, deck)
        if "SOMMERFELD SOLUTION" not in report:
            raise ValueError("missing ground")
        z = wires.impedance(report, [port])
        yield dict(medium=medium_name, case=name, R_ohm=z.real, X_ohm=z.imag)
        if smoke:
            return


def feeder(onec, smoke):
    from ..paired import feeder

    for phase in feeder.STATIONS:
        report = original(onec, feeder.antenna(phase, 36))
        yield dict(beta_h=phase, **feeder.terminal(report, 36))
        if smoke:
            return


def box(onec, smoke):
    from experiments.solvers.validation.cube import deck, measurements

    for pos, f, _ in measurements():
        report = original(onec, deck(pos, f, 11, 8))
        (source,) = input_rows(report)
        if source[:3] != (1, 1, 1):
            raise ValueError("unexpected box feed")
        y = 1000 * source[3]
        yield dict(position=pos, frequency_mhz=f, G_mS=y.real, B_mS=y.imag)
        if smoke:
            return


def main():
    studies = {
        f.__name__: f for f in (wires.yagi, wires.hertel, media, feeder, box, scan)
    }
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("onec", type=Path)
    parser.add_argument("study", choices=studies)
    parser.add_argument("--ek", action="store_true")
    parser.add_argument("--smoke", action="store_true")
    args = parser.parse_args()
    check_build(args.build, args.onec)
    fn = studies[args.study]
    if args.study in ("yagi", "hertel"):
        directory, runner = (
            (args.build, extended) if args.ek else (args.onec, open_batch)
        )
        emit(fn(directory, args.smoke, runner=runner))
    elif args.ek:
        parser.error("use the existing paired runs for the other EK comparisons")
    else:
        emit(fn(args.onec, args.smoke))


if __name__ == "__main__":
    main()
