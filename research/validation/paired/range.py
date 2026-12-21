"""NEC2DX replication of the NBS TN 1089 minimum-loss scans."""

import argparse
import math
from pathlib import Path
import re

from ..nbs.replay import Z0, pairs
from .native import emit, run, verify, wire


def geometry(pair, cm):
    cards = ["CE"]
    for i, (x, height) in enumerate(((0, 2), (pair.distance_m, cm / 100))):
        ends = [
            (x, s, height) if pair.pol == "h" else (x, 0, height + s)
            for s in (-pair.half_m, -0.005, 0.005, pair.half_m)
        ]
        for j, count in enumerate((8, 1, 8)):
            cards.append(
                wire(3 * i + j + 1, count, ends[j], ends[j + 1], pair.radius_m)
            )
    return "\n".join([*cards, "GE 1", "GN 1", f"FR 0 1 0 0 {pair.mhz}"]) + "\n"


def loaded(pair, cm):
    # One volt open circuit, 100 ohm source and load resistances.
    return geometry(pair, cm) + (
        f"LD 4 2 1 1 {Z0}\nLD 4 5 1 1 {Z0}\nEX 0 2 1 0 1\nPT 0 5 1 1\nXQ\nEN\n"
    )


def observations(build, pair, heights):
    for i in range(0, len(heights), 12):
        cms = heights[i : i + 12]
        report = run(build, [loaded(pair, cm) for cm in cms])
        blocks = report.split("CURRENTS AND LOCATION")[1:]
        for cm, block in zip(cms, blocks, strict=True):
            (line,) = re.findall(r"^ +26 +5 +[^\n]+", block, re.M)
            fields = line.split()
            current = complex(*map(float, fields[6:8]))
            mag = abs(current)
            if len(fields) != 10 or not math.isclose(
                mag, float(fields[8]), rel_tol=1.2e-4
            ):
                raise ValueError("unexpected receiver current")
            # P_load = R*|I|²/2, P_available = 1/(8R), |S21| = 2R*|I|.
            ratio = 2 * Z0 * mag
            if not 0 < ratio < 1:
                raise ValueError("unexpected transmission")
            yield cm, -20 * math.log10(ratio)


def scan(build, pair, smoke):
    heights = [200] if smoke else pair.scan_cm
    values = list(observations(build, pair, heights))
    if len(values) != len(heights):
        raise ValueError("incomplete scan")
    height, loss = min(values, key=lambda p: p[1])
    return dict(
        mhz=pair.mhz,
        pol=pair.pol,
        separation_m=pair.distance_m,
        samples=len(heights),
        rx_cm=height,
        loss_db=f"{loss:.6f}",
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("build", type=Path)
    p.add_argument("--smoke", action="store_true")
    args = p.parse_args()
    verify(args.build)
    cases = [v for v in pairs() if not args.smoke or v.mhz == 143]
    emit(scan(args.build, v, args.smoke) for v in cases)
