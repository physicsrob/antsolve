"""Compare aperture measurements operand by operand, without rerunning the solver."""

from argparse import ArgumentParser
from dataclasses import dataclass
import json
from pathlib import Path

from . import check


@dataclass(frozen=True)
class Reading:
    name: str
    terminals: tuple
    displacement: complex
    metal: complex
    inside: complex
    slopes: tuple[complex, complex]

    @property
    def magnetic(self):
        return self.terminals[3]

    @property
    def subtraction(self):
        return self.magnetic - self.metal


def read(row):
    name = row["case"]
    y, rim, z, _ = check.test(row, name)
    h = complex(*row["magnetic_9"])
    cut = complex(*row["cuts"]["cut"][0])
    _, disk = check.vector(row["loop_5"])
    slopes = tuple(check.vector(row["slopes"]))
    if row["shifted"]:
        check.require(abs(slopes[0] - slopes[1]) < 1e-10, "charge jumps inside a row")
    sample = Reading(name, (y, rim, z, h), disk, cut, complex(*row["inside_5"]), slopes)
    check.require(abs(h - cut - disk) < 0.001 * abs(y), "circulation with higher line order")
    if name == "r24n2":
        full_h, full_cut, full_y = check.vector(row["full"])
        full = json.loads((check.ROOT / "rings24.json").read_text())
        full_e = complex(*full["loop_5"][1])
        for a, b in ((y, full_y), (cut, full_cut), (h, full_h)):
            check.require(abs(a / b - 1) < 1e-4, "full-mesh anchor")
        check.require(abs(disk / full_e - 1) < 0.005, "anchor electric flux")
        check.require(
            abs(sample.subtraction / (full_h - full_cut) - 1) < 0.005, "anchor subtraction"
        )
    if name == "r24n32f4":
        h7, disk7 = check.vector(row["loop_7"])
        check.require(abs(disk7 / disk - 1) < 0.005, "area quadrature")
        check.require(abs((h7 - cut) / disk7 - 1) < 0.005, "higher-order subtraction")
        check.require(abs(sample.subtraction / disk7 - 1) < 0.005, "higher-order electric flux")
    return sample


def compare(first, second, label):
    check.compare(first.terminals, second.terminals, label)
    a, b = first.displacement, second.displacement
    field = abs(b / a - 1)
    subtraction = abs(second.subtraction / first.subtraction - 1)
    print(
        f"  ΔD {abs(a - b) * 1e6:.5f} µA    ΔD / terminal {abs((a - b) / first.terminals[0]):.6%}"
        f"    ΔD / D {field:.3%} by flux, {subtraction:.3%} by subtraction"
    )
    print(
        f"  Δmagnetic {(second.magnetic - first.magnetic) * 1e6:.4f} µA"
        f"    Δmetal {(second.metal - first.metal) * 1e6:.4f} µA"
        f"    Δinside {(second.inside - first.inside) * 1e6:.4f} µA"
    )
    return field < 0.01 and subtraction < 0.01


def measurements(directory):
    if directory is None:
        lines = (check.ROOT / "displacement.jsonl").read_text().splitlines()
    else:
        lines = [p.read_text() for p in sorted(directory.glob("r[0-9]*n*.json"))]
    table = {}
    for line in lines:
        row = json.loads(line)
        factor = row.get("focus", 1)
        suffix = (f"f{factor}" if factor > 1 else "") + ("s" if row["shifted"] else "")
        key = f"r{row['rings']}n{row['intervals']}{suffix}"
        check.require(key == row["case"] and key not in table, "unexpected aperture measurement")
        table[key] = read(row)
    for _, sample in sorted(table.items()):
        err = abs(sample.subtraction / sample.displacement - 1)
        print(
            f"{sample.name:9}  electric {1e6 * sample.displacement:.5f} µA"
            f"    magnetic minus metal {1e6 * sample.subtraction:.5f} µA    difference {err:.4%}"
            f"    current slope jump {abs(sample.slopes[1] - sample.slopes[0]):.5g} A/m"
        )
    return table


def assess(table):
    previous = table["r24n2"]
    for m in (4, 8, 16, 32):
        current = table[f"r24n{m}"]
        compare(previous, current, f"{m // 2} to {m} axial intervals")
        previous = current
    first, target = table["r24n32f2"], table["r24n32f4"]
    compare(previous, first, "First local bisection")
    tests = dict(
        local=compare(first, target, "Second local bisection"),
        roof=compare(table["r12n32f4"], target, "12 to 24 roof rings"),
        shifted=compare(target, table["r24n32f4s"], "Half-step shift at the cut"),
        outer=compare(target, table["r24n64f2"], "Double the remaining axial intervals"),
        estimates=all(abs(s.subtraction / s.displacement - 1) < 0.005 for s in table.values()),
    )
    print("Final weak-term checks", tests)
    return all(tests.values())


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("directory", nargs="?", type=Path)
    check.require(assess(measurements(parser.parse_args().directory)), "weak displacement limits")
