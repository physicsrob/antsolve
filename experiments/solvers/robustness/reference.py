"""Replay straight-wire controls in NEC2DX, compatibility mode and Antsolve."""

import argparse
import csv
import math
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory

import antsolve
from compatibility.fortran.driver import DX, execute
from compatibility.reports import read_report

from .check import tap_cases


def examples():
    for count, text in tap_cases():
        yield f"tap-{count or 'split'}", text.encode("ascii")
    yield "low-20mm", Path(__file__).with_name("low-dipole.nec").read_bytes()
    # The active width now changes with count. Each case tests power on
    # its own. Do not use the series as a fixed-feed convergence test.
    for n in (21, 41, 81):
        data = f"""CE Uniform dipole
GW 1 {n} -5.1 0 .7 5.1 0 .7 .001
GE
FR 0 1 0 0 14.2
GN 0 0 0 0 80 4
EX 0 1 {(n+1)//2} 0 1
RP 0 91 73 1002 0 0 1 5
EN
"""
        yield f"low-uniform-{n}", data.encode("ascii")


def reference(build, data):
    with TemporaryDirectory() as tmp:
        folder = Path(tmp) / "case"
        listing = execute(build, folder, DX, data)
        if (folder / "nec2dx.stderr").read_bytes() or (folder / "case.nec").read_bytes() != data:
            raise ValueError("unexpected NEC2DX diagnostics or input conversion")
    (feed,) = (t for t in read_report(listing).tables if t.kind == "feed")
    (row,) = feed.rows
    z = complex(*row[6:8])
    if b"RP " not in data:
        return z, None
    (average,) = re.findall(
        r"AVERAGE POWER GAIN=\s*(\S+)\s+SOLID ANGLE USED IN AVERAGING=\(\s*2\.0000\)", listing
    )
    return z, float(average) / 2


def simulate(solver, data):
    (result,) = solver.simulate(data).results
    fraction = None
    if b"RP " in data:
        pattern = result.observations[0].pattern
        fraction = pattern.average_gain * pattern.solid_angle_sr / (4 * math.pi)
    return result.impedances[0], fraction


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path, required=True)
    args = parser.parse_args()
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["case", "method", "R_ohm", "X_ohm", "upward_fraction"])
    for name, data in examples():
        ref = reference(args.build.resolve(), data)
        compat = simulate(antsolve.NEC2(), data)
        for x, y in zip(ref, compat, strict=True):
            if x is None and y is None:
                continue
            if x is None or y is None or abs(x - y) > 1e-5 * abs(x):
                raise ValueError(f"unexpected compatibility discrepancy on {name}: {x}, {y}")
        for method, (z, fraction) in (
            ("nec2dx", ref),
            ("nec2", compat),
            ("default", simulate(antsolve.DefaultSolver(), data)),
        ):
            writer.writerow(
                [
                    name,
                    method,
                    f"{z.real:.10g}",
                    f"{z.imag:.10g}",
                    "" if fraction is None else f"{fraction:.10g}",
                ]
            )


if __name__ == "__main__":
    main()
