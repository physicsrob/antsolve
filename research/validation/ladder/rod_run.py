"""Solve the three bare-rod fixtures without reading the measured responses."""

import argparse
import csv
from math import pi, sin
from pathlib import Path

from experiments.check_reports import input_rows
from ..expanded.engines import check_build, original
from ..paired.native import run, wire
from ..paired.wires import pattern, program
from .rods import HEIGHT, RADIUS, SPACING, VOLTAGE, currents, cuts, surface

WIRE = {
    "nominal": {},
    "coarse": {"n": 8},
    "fine": {"n": 16},
    "short": {"span": 0.010},
    "long": {"span": 0.030},
}
SURFACE = {
    "nominal": {},
    "fine": {"level": 2},
    "angular": {"m": 2},
    "short": {"span": 0.010},
    "long": {"span": 0.030},
    "tight": {"bend": 1.5},
    "wide": {"bend": 3.0},
}


def deck(case, n=12, span=0.020):
    """Both rods point up. Tags 3 and 6 are their upper parts."""
    h, x = HEIGHT[case], SPACING / 2
    count = round(h / 0.25) * n
    cards = []
    for offset, a in ((0, -x), (3, x)):
        ends = (-h, -span / 2, span / 2, h)
        for i, number in enumerate((count, 1, count)):
            cards.append(wire(offset + i + 1, number, (a, 0, ends[i]), (a, 0, ends[i + 1]), RADIUS))
    if case.startswith("folded"):
        for i, z in enumerate((h, -h)):
            cards.append(wire(7 + i, 2, (-x, 0, z), (x, 0, z), RADIUS))
    cards += [
        "GE 0",
        "FR 0 1 0 0 300",
        f"EX 0 2 1 0 {VOLTAGE:g}",
        "RP 0 37 37 0 0 0 2.5 5",
    ]
    return program(cards), count


def watts_ratio(gain, stride):
    """Average over 0–90 theta, 0–180 phi. Reflections in z and y leave gain unchanged."""
    n = 36 // stride

    def weights():
        for i in range(n + 1):
            yield i, (1 if i in (0, n) else 4 if i % 2 else 2) / (3 * n)

    return (
        pi
        / 2
        * sum(
            w * v * sin(pi * i / (2 * n)) * 10 ** (gain[i * 90 / n, j * 180 / n] / 10)
            for i, w in weights()
            for j, v in weights()
        )
    )


def listing(case, report, count, span=0.020):
    import numpy as np

    (source,) = input_rows(report)
    if source[:3] != (2, count + 1, VOLTAGE):
        raise ValueError("unexpected driven segment or voltage")
    data = {3: [], 6: []}
    block = report.split("CURRENTS AND LOCATION")[1].split("RADIATION PATTERNS")[0]
    for line in block.splitlines():
        f = line.split()
        if len(f) == 10 and f[0].isdigit() and f[1] in {"3", "6"}:
            data[int(f[1])].append((float(f[4]), complex(*map(float, f[6:8]))))

    s = span / 2 + (np.arange(count) + 0.5) * (HEIGHT[case] - span / 2) / count
    z = [z for _, z in cuts(case)]
    pair = []
    for samples in data.values():
        centers, values = zip(*samples, strict=True)
        if len(samples) != count or not np.allclose(centers, s * 300 / 299.8, rtol=0, atol=5.01e-5):
            raise ValueError("unexpected rod coordinates")
        if not s[0] <= z[0] < z[-1] <= s[-1]:
            raise ValueError("interpolation would extrapolate beyond the last centre")
        pair.append(np.interp(z, s, values))
    gain = pattern(report, ((2.5 * i, 5 * j) for i in range(37) for j in range(37)))
    return 1 / source[3], watts_ratio(gain, 1), watts_ratio(gain, 2), *pair


def native(case, name, variant, build, onec):
    settings = WIRE[variant]
    cards, count = deck(case, **settings)
    report = run(build, [cards]) if name == "nec2" else original(onec, cards)
    return listing(case, report, count, settings.get("span", 0.020))


def default(case, variant):
    tx = surface(case, **SURFACE[variant])
    pair = currents(case, tx)
    fine, coarse = ((tx.radiated_power(order=q) / tx.accepted_power).item() for q in (12, 8))
    return (
        tx.impedance.item() / 2,
        fine,
        coarse,
        pair.first.numpy(),
        pair.second.numpy(),
    )


def record(case, name, variant, result):
    zin, power, coarse, j1, j2 = result
    for (beta, _), first, second in zip(cuts(case), j1 * 1e3, j2 * 1e3, strict=True):
        yield dict(
            case=case,
            solver=name,
            variant=variant,
            beta_z_rad=beta,
            R_ohm=zin.real,
            X_ohm=zin.imag,
            power_ratio=power,
            sparse_ratio=coarse,
            I1_re_mA_V=first.real,
            I1_im_mA_V=first.imag,
            I2_re_mA_V=second.real,
            I2_im_mA_V=second.imag,
        )


def solve(out, build, onec):
    import torch

    check_build(build, onec)
    torch.set_num_threads(1)
    with out.open("x", newline="") as target, torch.no_grad():
        writer = None
        for case in HEIGHT:
            for name, variants in (
                ("nec2", WIRE),
                ("opennec", WIRE),
                ("default", SURFACE),
            ):
                for variant, settings in variants.items():
                    if "bend" in settings and not case.startswith("folded"):
                        continue
                    result = (
                        default(case, variant)
                        if name == "default"
                        else native(case, name, variant, build, onec)
                    )
                    for row in record(case, name, variant, result):
                        if writer is None:
                            writer = csv.DictWriter(target, list(row), lineterminator="\n")
                            writer.writeheader()
                        writer.writerow(row)
                    target.flush()
                    print(case, name, variant, result[0], result[1], flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("out", type=Path)
    cli.add_argument("build", type=Path)
    cli.add_argument("onec", type=Path)
    solve(**vars(cli.parse_args()))
