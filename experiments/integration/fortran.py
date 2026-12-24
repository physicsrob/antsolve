"""Evaluate the study cut list in the local Fortran NEC2DX build.

The optimized dimensions start from Martin Steyer's 70 cm Yagi (DK7ZB).
https://dk7zb.darc.de/PVC-Yagis/14-Ele-70cm.htm
"""

from argparse import ArgumentParser
import csv
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np

from compatibility.fortran.driver import DX, execute
from compatibility.reports import read_report


def sweep(build):
    deck = Path(__file__).parent / "evidence" / "rounded.nec"
    with TemporaryDirectory() as folder:
        report = execute(build, Path(folder) / "yagi", DX, deck.read_bytes())
    tables = read_report(report).tables
    feeds = [t for t in tables if t.kind == "feed"]
    patterns = [t for t in tables if t.kind == "RP"]
    for mhz, feed, pattern in zip(np.linspace(430, 440, 41), feeds, patterns, strict=True):
        if not mhz == feed.frequency_mhz == pattern.frequency_mhz:
            raise ValueError("unexpected reference frequency")
        if [row[:2] for row in pattern.rows] != [(90, phi) for phi in range(361)]:
            raise ValueError("unexpected reference pattern")
        (port,) = feed.rows
        z = complex(*port[6:8])
        rho = abs((z - 50) / (z + 50))
        gain = np.array([r[4] for r in pattern.rows])
        rejection = gain[0] - gain[90:271].max()
        realized = gain[0] + 10 * np.log10(1 - rho**2)
        yield mhz, z.real, z.imag, rejection, realized, (1 + rho) / (1 - rho)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(["mhz", "r_ohm", "x_ohm", "rejection_db", "realized_dbi", "swr"])
    out.writerows(sweep(parser.parse_args().build.resolve()))
