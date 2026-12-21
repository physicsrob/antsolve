"""Generate fixed coaxial source cases and independent controls."""

import argparse
import csv
from dataclasses import replace
from math import exp, pi, sqrt
from pathlib import Path
import time

from .fixture import Domain, ETA, Fixture
from .curves import tracks

BASE = Fixture()
CASES = {
    "continuation": BASE,
    "inch": Fixture(rod=0.0003175, pin=0.0003175, jacket=0.0018542, wall=0.0018542),
    "narrow": replace(BASE, wall=BASE.pin * exp(50 * 2 * pi * sqrt(BASE.fill) / ETA)),
    "wide": replace(BASE, wall=2 * BASE.wall),
    "air": replace(BASE, fill=1),
    "strip1": replace(BASE, start=0.001),
    "strip4": replace(BASE, start=0.004),
    "step": replace(BASE, pin=2 * BASE.pin, start=0.001),
    "proud": replace(BASE, pin=2 * BASE.pin, start=0.001, step=0.001),
    "bare": replace(BASE, eps=1),
    "tip4": replace(BASE, exposed=0.004),
}
REF = Fixture(height=0.03125, rod=0.00117, pin=0.00117, jacket=0.00220, wall=0.00220, eps=1, fill=1)
SCREEN = (0.4, 0.42, 0.43, 0.46)
GRID = tuple(n / 100 for n in range(36, 52))
DEPTH = 0.0254


def record(name, domain, x, level, depth=0):
    start = time.process_time()
    result = domain.solve(x, depth)
    print(
        f"{name:13s} x={x:.8f} L{level}  {result['Y'] * 1000:.5f} mS  CPU {time.process_time() - start:.2f} s",
        flush=True,
    )
    return dict(
        case=name,
        x=x,
        level=level,
        depth_mm=1000 * depth,
        z0=domain.geo.z0,
        n=result["n"],
        residual=result["residual"],
        cutoff_error=result["cutoff_error"],
        gamma_re=result["gamma"].real,
        gamma_im=result["gamma"].imag,
        G_mS=1000 * result["Y"].real,
        B_mS=1000 * result["Y"].imag,
        accepted_mW=result["accepted"] * 1000,
        radiated_mW=result["radiated"] * 1000,
        dBi=result["dBi"],
        remote_G_mS=1000 * result["remote"].real if depth else "",
        remote_B_mS=1000 * result["remote"].imag if depth else "",
        mid_G_mS=1000 * result["middle"].real if depth else "",
        mid_B_mS=1000 * result["middle"].imag if depth else "",
        incident_error=result.get("incident_error", ""),
        input_mW=result["input_power"] * 1000 if depth else "",
    )


def generate(folder, part):
    if part == "reference":
        domain = Domain(REF, 1)
        for f in (2.08, 2.11, 2.133, 2.15, 2.18):
            yield record("vacuum", domain, f * 1000 * 2 * REF.height / 299.8, 1)
    elif part == "screen":
        for name, g in CASES.items():
            domain = Domain(g, 1)
            for x in SCREEN:
                yield record(name, domain, x, 1)
    elif part == "curves":
        for name, g in CASES.items():
            domain = Domain(g, 1)
            for x in GRID:
                if x not in SCREEN:
                    yield record(name, domain, x, 1)
    elif part == "extension":
        for level in (1, 2):
            domain = Domain(REF, level)
            frequencies = (2.185, 2.19, 2.2, 2.23) if level == 1 else (2.133, 2.19)
            for f in frequencies:
                yield record("vacuum", domain, f * 1000 * 2 * REF.height / 299.8, level)
    elif part == "controls":
        curves = tracks(folder)
        for name, g in CASES.items():
            for level in (1, 2):
                domain = Domain(g, level)
                yield record(name, domain, curves[name].crossing(), level)
                if name == "continuation":
                    for shift in ("plane-6.35", "plane-12.7"):
                        yield record(name, domain, curves[shift].crossing(), level)
                    if level == 1:
                        for x in (0.385, 0.405, 0.425, 0.445, 0.465, 0.485):
                            yield record(name, domain, x, level)
                    else:
                        for x in (0.4, 0.43, 0.46):
                            yield record(name, domain, x, level)
                if name in ("continuation", "proud", "wide"):
                    yield record(name, domain, 0.43, level, DEPTH)
                    if level == 2 and name != "continuation":
                        yield record(name, domain, 0.43, level)


def save(folder, part):
    folder.mkdir(parents=True, exist_ok=True)
    with (folder / (part + ".csv")).open("x", newline="") as handle:
        writer = None
        for item in generate(folder, part):
            if writer is None:
                writer = csv.DictWriter(handle, list(item), lineterminator="\n")
                writer.writeheader()
            writer.writerow(item)
            handle.flush()


if __name__ == "__main__":
    parts = ("reference", "screen", "curves", "extension", "controls")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    cli.add_argument("part", choices=(*parts, "all"))
    args = cli.parse_args()
    for part in parts:
        if args.part in (part, "all"):
            save(args.folder, part)
