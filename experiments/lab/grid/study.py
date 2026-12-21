"""Find reflection minima and retain the actual field samples for each grid."""

from argparse import ArgumentParser
import csv
from pathlib import Path
from time import process_time

import numpy as np

from .yee import Grid, Model

CASES = {
    "n10": Grid(),
    "n20": Grid(20),
    "n40": Grid(40),
    "n80": Grid(80),
    "n160": Grid(160),
    "feed": Grid(80, region="feed"),
    "middle": Grid(80, region="middle"),
    "tip": Grid(80, region="tip"),
    "both": Grid(80, region="both"),
    "fine10": Grid(10, radial=2),
    "fine80": Grid(80, radial=2),
    "far10": Grid(10, end=125),
    "far80": Grid(80, end=125),
    "x": Grid(pin=1.2, wall=2.2),
    "y": Grid(pin=12 * 0.099875, wall=22 * 0.099875),
}


def minimum(name, geo):
    start = process_time()
    model = Model(geo)
    samples = []

    def triplet(center, step):
        response = []
        for offset in (-step, 0.0, step):
            f = center + offset
            gamma, flux = model.observe(f)
            response.append(abs(gamma) ** 2)
            samples.append(
                dict(
                    case=name,
                    cells=geo.cells,
                    radial=geo.radial,
                    region=geo.region,
                    pin_mm=geo.pin,
                    wall_mm=geo.wall,
                    end_mm=geo.end,
                    n=model.size,
                    GHz=f,
                    gamma_re=gamma.real,
                    gamma_im=gamma.imag,
                    flux=flux,
                )
            )
        low, mid, high = response
        if low + high <= 2 * mid:
            raise ValueError("curvature")
        return center + step * (low - high) / (2 * (low + high - 2 * mid))

    estimate = triplet(2.16, 0.04)
    next_estimate = triplet(estimate, 0.004)
    final = triplet(next_estimate, 0.00020)
    if abs(final - next_estimate) > 0.00018:
        raise ArithmeticError(f"{name} unbracketed minimum, {next_estimate=}, {final=}")
    center = samples[-2]
    depth = 20 * np.log10(abs(complex(center["gamma_re"], center["gamma_im"])))
    print(
        f"{name:8s} {model.size:6d} {final * 1000:.5f} MHz {depth:.3f} dB {process_time() - start:.2f}s",
        flush=True,
    )
    return samples


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument("cases", nargs="*")
    args = p.parse_args()
    with args.out.open("x", newline="") as f:
        w = None
        for key in args.cases or CASES:
            rows = minimum(key, CASES[key])
            if w is None:
                w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
                w.writeheader()
            w.writerows(rows)
            f.flush()
