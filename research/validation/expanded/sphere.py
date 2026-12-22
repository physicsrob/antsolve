"""Solve a dipole beside Rolly's sphere. No measured ordinates enter these runs."""

from argparse import ArgumentParser
from pathlib import Path

from ..paired.native import emit, run
from ..paired.wires import pattern
from .engines import Deck, WIRES, check_build, original, vertical

FREQUENCIES = (8700, 9740)
ANGLES = tuple(range(0, 360, 10))
# Alter one feature of the level 6 case at a time.
CASES = {
    "bare": dict(level=0),
    "coarse": dict(level=4),
    "medium": dict(level=6),
    "fine": dict(level=8),
    "inscribed": dict(match=False),
    "wire": dict(arm=24, parts=6, m=3),
    "thin": dict(radius=0.00025),
    "thick": dict(radius=0.00075),
    "drive": dict(span=0.001),
    "low": dict(epsilon=5.7),
    "high": dict(epsilon=6.3),
    "loss": dict(epsilon=6 - 0.12j),
}
GAPS = {
    f"gap{gap}-{level}": dict(center=(gap + 9.5) / 1000, level=level)
    for gap in (5, 20)
    for level in (6, 8)
}


def default(
    f,
    case,
    *,
    level=6,
    match=True,
    arm=16,
    parts=4,
    m=2,
    span=0.002,
    radius=0.0005,
    epsilon=6.0,
    center=0.0195,
    angles=ANGLES,
):
    import numpy as np
    import torch
    from antsolve import DefaultSolver
    from antsolve.solvers.joint import round_dipole, sphere

    port = round_dipole(
        (0, 0, -0.009), (0, 0, 0.009), radius, span, arm=arm, parts=parts, m=m
    )
    body = {}
    if level:
        ball = sphere((center, 0, 0), 0.0095, level, match_volume=match)
        body = dict(solid=ball, epsilon_r=epsilon)
    with torch.no_grad():
        answer = DefaultSolver().solve_surfaces(port, frequency_hz=f * 1e6, **body)
        # E-plane. Measure from the ray from the feed toward the sphere.
        a = np.deg2rad(np.arange(360))
        unit = np.stack([np.cos(a), 0 * a, np.sin(a)], axis=1)
        pol = np.stack([-np.sin(a), 0 * a, np.cos(a)], axis=1)
        fields = answer.far_field(unit).numpy()
        field = abs((fields * pol).sum(1))
        z = answer.impedance.item()
        peak = field.max()
        p = answer.accepted_power.item()
        radiation = answer.radiated_power(order=12).item()
        for angle in angles:
            yield dict(
                MHz=f,
                case=case,
                angle=angle,
                normalized_E=field[angle] / peak,
                peak_V=peak,
                peak_angle=int(field.argmax()),
                R=z.real,
                X=z.imag,
                accepted_W=p,
                radiated_W=radiation,
                out_of_plane=max(abs(fields[:, 1])) / peak,
            )


def controls(paths, angles=ANGLES):
    """Print the response of the same dipole with the finite sphere omitted."""
    build, onec = paths
    check_build(build, onec)
    deck = Deck((vertical(1, 9, -0.009, 0.009, 0.0005),), 1, 5, 5)
    for f in FREQUENCIES:
        for solver in WIRES:
            text = deck.render(solver, f).replace("XQ", "RP 0 181 1 1000 0 0 1 0")
            report = original(onec, text) if solver == "opennec" else run(build, [text])
            cut = pattern(report, [(i, 0) for i in range(181)])
            peak = max(cut.values())
            for a in angles:
                # Axially symmetric dipole. Fold into theta in [0, 180].
                theta = abs((a + 90) % 360 - 180)
                db = cut[theta, 0]
                yield dict(
                    MHz=f,
                    solver=solver,
                    angle=a,
                    dBi=db,
                    normalized_E=10 ** ((db - peak) / 20),
                )


def sweep(f, cases):
    import torch

    torch.set_num_threads(1)
    for case, params in cases.items():
        yield from default(f, case, **params)


def curves(paths):
    """One degree instead of ten for drawing the antenna lobes."""
    import torch

    torch.set_num_threads(1)
    angles = range(360)
    bare = {
        (r["MHz"], r["angle"], r["solver"]): r["normalized_E"]
        for r in controls(paths, angles)
    }
    for f in FREQUENCIES:
        for r in default(f, "fine", angles=angles, **CASES["fine"]):
            a = r["angle"]
            yield dict(
                MHz=f,
                angle=a,
                nec2_bare=bare[f, a, "nec2"],
                opennec_bare=bare[f, a, "opennec"],
                default=r["normalized_E"],
            )


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    parser = cli.add_mutually_exclusive_group(required=True)
    parser.add_argument("--native", type=Path, nargs=2)
    parser.add_argument("--curves", type=Path, nargs=2)
    parser.add_argument("--mhz", type=int, choices=FREQUENCIES)
    parser.add_argument(
        "--refine", action="store_true", help="high permittivity at 8.70 GHz"
    )
    cli.add_argument("--gaps", action="store_true", help="the other gaps of Fig. 2")
    args = cli.parse_args()
    if not args.mhz and args.gaps:
        cli.error("use --gaps with --mhz")
    if args.native:
        emit(controls(args.native))
    elif args.curves:
        emit(curves(args.curves))
    elif args.refine:
        emit(sweep(8700, {"high-fine": dict(level=8, epsilon=6.3)}))
    else:
        emit(sweep(args.mhz, GAPS if args.gaps else CASES))
