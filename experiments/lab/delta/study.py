"""Predict the fixed insulated-dipole cases with the public CPU solver."""

import argparse
import csv
from dataclasses import dataclass
from pathlib import Path

from antsolve import DefaultSolver
from antsolve.solvers.axial import AirGap, Jacket, VoltageSpan

from .curves import tracks


@dataclass(frozen=True)
class Geometry:
    length: float = 203.2
    metal: float = 0.315
    jacket: float = 1.85
    eps: complex = 2.3
    width: float = 2
    disk: float = 0  # multiple of metal radius, zero selects the sheet model
    strip: float = 0  # total bare across sheet drive
    exposed: float = 0  # bare at each tip
    film: float = 0  # radial air thickness

    def arguments(self):
        width = self.width * 1e-3
        radius = self.metal * 1e-3
        feed = AirGap(width, self.disk * radius) if self.disk else VoltageSpan(width)
        jacket = None
        if self.jacket:
            jacket = Jacket(
                self.jacket * 1e-3,
                self.eps,
                start=self.strip * 0.5e-3 if self.strip else None,
                end=(0.5 * self.length - self.exposed) * 1e-3,
                inner_radius=radius + self.film * 1e-3,
            )
        return dict(length=self.length * 1e-3, radius=radius, jacket=jacket, feed=feed)


CASES = {
    "sheet": Geometry(),
    "gap": Geometry(disk=1),
    "tips4": Geometry(exposed=4),
    "tips8": Geometry(exposed=8),
    "eps20": Geometry(eps=2),
    "film": Geometry(film=0.050),
    "half": Geometry(disk=0.5),
    "added": Geometry(disk=1, length=205.2),
    "strip": Geometry(strip=2),
    "wide": Geometry(width=10.16),
    "caps8": Geometry(disk=1, exposed=8),
    "short": Geometry(length=201.2),
    "long": Geometry(length=205.2),
    "inch": Geometry(metal=0.3175, jacket=1.8542),
    "eps22": Geometry(eps=2.2),
    "eps24": Geometry(eps=2.4),
    "loss": Geometry(eps=2.3 - 0.023j),
    "bare": Geometry(jacket=0),
}
FULL = ("sheet", "gap", "tips4", "tips8", "eps20", "film")
CENTRE = tuple(n / 100 for n in range(36, 52))
WINGS = (0.10, 0.15, 0.20, 0.25, 0.30, 0.325, 0.35, 0.525, 0.55, 0.60, 0.65, 0.70, 0.75, 0.80)
LOCAL = (0.41, 0.42, 0.43, 0.44)


def evaluate(name, x, level, power):
    f = x * 299.8e6 / 0.2032
    ans = DefaultSolver().solve_dipole(frequency_hz=f, level=level, **CASES[name].arguments())
    y = ans.current.item() * 1000
    out = dict(
        case=name,
        level=level,
        x=x,
        MHz=f * 1e-6,
        G_mS=y.real,
        B_mS=y.imag,
        residual=ans.relative_residual,
        accepted_mW=ans.accepted_power.item() * 1000,
        heat_mW=ans.absorbed_power().item() * 1000,
        radiated_mW=ans.radiated_power().item() * 1000 if power else "",
    )
    print(name, level, f"{x:.8f}", f"{y:.6f}", flush=True)
    return out


def sweep(which):
    for name in which:
        if name in FULL:
            grid = CENTRE
        elif name == "bare":
            grid = (0.44, 0.46, 0.47, 0.48, 0.49)
        elif name == "caps8":
            grid = (0.42, 0.43, 0.44, 0.45)
        else:
            grid = LOCAL
        for x in grid:
            yield evaluate(name, x, 1, False)


def generate(folder, part):
    if part == "base":
        yield from sweep(["sheet"])
    if part == "wings":
        for x in WINGS:
            yield evaluate("sheet", x, 1, False)
    if part == "curves":
        yield from sweep(FULL[1:])
    if part == "screen":
        yield from sweep(name for name in CASES if name not in FULL)
    if part == "inch":
        for x in CENTRE:
            if x not in LOCAL:
                yield evaluate("inch", x, 1, False)
    if part == "controls":
        curves = tracks(folder)
        for name in (*FULL, "inch", "loss"):
            x = curves[name].crossing()
            for level in (1, 2):
                yield evaluate(name, x, level, True)
        for x in (0.125, 0.275, 0.385, 0.405, 0.425, 0.445, 0.465, 0.485, 0.575, 0.725):
            yield evaluate("sheet", x, 1, True)
            if x in (0.385, 0.465):
                yield evaluate("sheet", x, 2, True)


def save(folder, part):
    folder.mkdir(parents=True, exist_ok=True)
    with (folder / (part + ".csv")).open("x", newline="") as handle:
        out = None
        for record in generate(folder, part):
            if out is None:
                out = csv.DictWriter(handle, list(record), lineterminator="\n")
                out.writeheader()
            out.writerow(record)
            handle.flush()


if __name__ == "__main__":
    parts = ("base", "wings", "curves", "screen", "inch", "controls")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    cli.add_argument("part", choices=(*parts, "all"))
    args = cli.parse_args()
    for name in parts:
        if args.part in (name, "all"):
            save(args.folder, name)
