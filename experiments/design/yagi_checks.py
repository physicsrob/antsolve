"""Check mesh changes and paired construction errors in the 14-element Yagi example.

Based on Martin Steyer's 70 cm Yagi (DK7ZB).
https://dk7zb.darc.de/PVC-Yagis/14-Ele-70cm.htm
"""

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np

from compatibility.fortran.driver import DX, execute
from compatibility.reports import read_report
from antsolve import DefaultSolver

ROOT = Path(__file__).resolve().parents[2]
NAMES = ("dk7zb", "default")


def deck(name, segments, error_mm, *, points=11):
    # The provided model has three wires at the feed and one per other element.
    data = (ROOT / f"examples/yagi-{name}.nec").read_text("ascii")
    length = error_mm[:14] / 1000
    move = np.r_[0, error_mm[14:], 0] / 1000
    output = []
    for line in data.splitlines():
        fields = line.split()
        if fields[0] == "GW":
            tag = int(fields[1])
            index = 0 if tag == 1 else 1 if tag <= 4 else tag - 3
            if tag != 3:
                fields[2] = str(segments // 2 if index == 1 else segments)
            fields[3] = fields[6] = f"{float(fields[3]) + move[index]:.8f}"
            if tag not in (3, 4):
                fields[5] = f"{float(fields[5]) - length[index] / 2:.8f}"
            if tag not in (2, 3):
                fields[8] = f"{float(fields[8]) + length[index] / 2:.8f}"
            line = " ".join(fields)
        elif fields[0] == "FR":
            line = f"FR 0 {points} 0 0 430 {10 / (points - 1):g}"
        elif fields[0] == "RP":
            # The two sides of the vertical array have mirror symmetry.
            line = "RP 0 1 181 1000 90 0 0 1"
        output.append(line)
    return ("\n".join(output) + "\n").encode("ascii")


def sweep(build, name, segments, error_mm, *, points=11):
    """Return rejection, realized gain, SWR and strongest rear angle at each frequency."""
    data = deck(name, segments, error_mm, points=points)
    if build is None:
        listing = DefaultSolver().simulate(data).listing
    else:
        with TemporaryDirectory() as tmp:
            folder = Path(tmp) / name
            listing = execute(build, folder, DX, data)
            if (folder / "nec2dx.stderr").read_bytes():
                raise ValueError("unexpected diagnostics from NEC2DX")
            if (folder / "case.nec").read_bytes() != data:
                raise ValueError("reference deck was adapted")
    tables = read_report(listing).tables
    feeds = [t for t in tables if t.kind == "feed"]
    cuts = [t for t in tables if t.kind == "RP"]
    angles = [(90, a) for a in range(181)]
    for mhz, feed, cut in zip(np.linspace(430, 440, points), feeds, cuts, strict=True):
        if len(feed.rows) != 1:
            raise ValueError("expected one feed per frequency")
        if feed.frequency_mhz != mhz or cut.frequency_mhz != mhz:
            raise ValueError("unexpected frequency")
        if [row[:2] for row in cut.rows] != angles:
            raise ValueError("unexpected directions")
    z = np.array([complex(*t.rows[0][6:8]) for t in feeds])
    gain = np.array([[row[4] for row in t.rows] for t in cuts])
    rho = abs((z - 50) / (z + 50))
    realized = gain[:, 0] + 10 * np.log10(1 - rho**2)
    swr = (1 + rho) / (1 - rho)
    # Both printed gains have two decimal places. Preserve ties at a dB threshold.
    rejection = (gain[:, 0] - gain[:, 90:].max(axis=1)).round(2)
    if not np.isfinite((rejection, realized, swr)).all():
        raise ValueError("invalid Yagi response")
    return rejection, realized, swr, 90 + gain[:, 90:].argmax(axis=1)


def measure(inputs):
    rejection, realized, swr, _ = sweep(*inputs)
    return f"{rejection.min():.2f}", f"{realized.min():.3f}", f"{swr.max():.3f}"


def cases(build):
    for n in (15, 19, 23, 27):
        yield "NEC2DX", n, 0, 0, build, np.zeros(26)
    for n in (15, 19, 23, 27):
        yield "Antsolve", n, 0, 0, None, np.zeros(26)
    draws = np.random.default_rng(20261218).uniform(-1, 1, size=(32, 26))
    for bound in (0.5, 1.0):
        for i, draw in enumerate(draws, 1):
            yield "NEC2DX", 23, bound, i, build, bound * draw


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path, default=ROOT / ".build/reference")
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    runs = list(cases(args.build.resolve()))
    writer = csv.writer(sys.stdout, lineterminator="\n")
    header = ["solver", "segments_per_element", "error_bound_mm", "draw"]
    metrics = ("min_rejection_db", "min_realized_dbi", "max_swr")
    writer.writerow(header + [f"{name}_{k}" for name in NAMES for k in metrics])
    jobs = [(build, name, n, errors) for _, n, _, _, build, errors in runs for name in NAMES]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        rows = iter(pool.map(measure, jobs))
        for case in runs:
            writer.writerow([*case[:4], *next(rows), *next(rows)])


if __name__ == "__main__":
    main()
