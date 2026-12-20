"""Replay the comparisons from saved complex matrices with the standard library."""

import csv
import json
from math import isfinite, pi, sqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
FEM = HERE.parents[1] / "physics" / "feed"
RADII = (0.25, 0.5, 0.75)
K = 2 * pi * 285e6 / 299.8e9
GAP = 2.0
ETA = 376.73
INDICES = range(3)
PAIRS = [(i, j) for i in INDICES for j in INDICES]


def read(grid):
    return json.loads((HERE / (grid + ".json")).read_text())


def flatten(a):
    return [complex(*x) for row in a for x in row]


def matrix(data, case, name="impedance"):
    return flatten(data[case][name])


def norm(values):
    return sqrt(sum(abs(x) ** 2 for x in values))


def difference(a, b):
    return [x - y for x, y in zip(a, b, strict=True)]


def relative(a, b):
    return norm(difference(a, b)) / norm(b)


def reference():
    z = {}
    with (FEM / "radius.csv").open() as f:
        for row in csv.DictReader(f):
            if row["grid"] == "base":
                for b, label in [(0.25, "025"), (0.75, "075")]:
                    z[int(row["collar"]), b] = complex(
                        float(row["R" + label]), float(row["X" + label])
                    )
    cubes = {}
    with (FEM / "dynamic.csv").open() as f:
        for row in csv.DictReader(f):
            if (row["grid"], row["mhz"], row["gap"], row["kind"]) != ("base", "285", "2", "rods"):
                continue

            def value(key):
                return complex(float(row[key + "_re"]), float(row[key + "_im"]))

            loaded = int(row["collar"])
            z[loaded, 0.5] = value("Z_ohm")
            if loaded:
                heat = float(row["heat_W"])
            else:
                for case, tag in [("arm", "cube"), ("gap", "bead")]:
                    cubes[case] = [value(f"dY_d{tag}_S"), value(f"dx_dY_d{tag}_Spm")]
    return z, heat, cubes


def observations(data):
    z = {}
    for loaded, case in enumerate(("air", "loaded")):
        values = matrix(data, case)
        for i, b in enumerate(RADII):
            z[loaded, b] = values[4 * i]
    heat = matrix(data, "loaded", "heat")[4].real / abs(z[1, 0.5]) ** 2
    # The existing independent FEM observations used the 0.5 mm source.
    cubes = {name: [complex(*m[1]) for m in row] for name, row in data.get("cubes", {}).items()}
    return z, heat, cubes


def change(z, b):
    return 1 / z[1, b] - 1 / z[0, b]


def discrepancies(a, b):
    z, h, c = a
    ref, heat, cubes = b
    return dict(
        ohms=max(abs(z[key] - ref[key]) for key in z),
        dY=max(abs(change(z, r) / change(ref, r) - 1) for r in RADII),
        heat=abs(h / heat - 1),
        **{
            name: max(abs(x / y - 1) for x, y in zip(values, cubes[name], strict=True))
            for name, values in c.items()
        },
    )


def jinc(radius):
    # 2 J1(x)/x for x below 0.005. The next term is smaller than 1e-24.
    x = radius * K
    return 1 - x * x / 8 + x**4 / 192 - x**6 / 9216


def slope(b, z):
    """Exact radius derivative in ohms per mm with the metal fixed."""
    x = K * b
    j2 = x * x / 8 - x**4 / 96 + x**6 / 3072 - x**8 / 184320
    return -4 * j2 * (z + 1j * ETA * GAP / (pi * K * b * b)) / (b * jinc(b))


def predict_radius(z, steps=64):
    """March the work derivative from 0.25 mm, checking both larger radii."""
    error = 0
    for case in (0, 1):
        value = z[case, RADII[0]]
        for start, stop in zip(RADII[:-1], RADII[1:], strict=True):
            h = (stop - start) / steps
            for i in range(steps):
                b = start + i * h
                a = slope(b, value)
                c = slope(b + h / 2, value + h * a / 2)
                d = slope(b + h / 2, value + h * c / 2)
                e = slope(b + h, value + h * d)
                value += h * (a + 2 * c + 2 * d + e) / 6
            error = max(error, abs(value - z[case, stop]))
    return error


def confined_work(data, steps=256):
    """Predict three voltages in each of two nonradiating source mixtures."""
    error = 0
    for driver in (1, 2):
        current = [-jinc(RADII[driver]) / jinc(RADII[0]), 0.0, 0.0]
        current[driver] = 1.0
        predicted = [0j] * 3
        for lo, hi in zip((0.0, *RADII[:-1]), RADII):
            h = (hi - lo) / steps
            for index in range(steps + 1):
                r = lo + h * index
                if r == 0:
                    continue
                weight = h / 3 * (1 if index in (0, steps) else 2 + 2 * (index % 2))
                p = [(min(r, b) / b) ** 2 * jinc(min(r, b)) for b in RADII]
                x = K * r
                j0 = 1 - x * x / 4 + x**4 / 64 - x**6 / 2304
                mix = sum(p[i] * current[i] for i in INDICES)
                for i in INDICES:
                    predicted[i] += (
                        1j * ETA * K * GAP / (2 * pi) * weight * p[i] * mix / (r * j0 * j0)
                    )
        for case in ("air", "loaded"):
            z = matrix(data, case)
            for i in INDICES:
                observed = sum(z[3 * i + j] * current[j] for j in INDICES)
                error = max(error, abs(observed - predicted[i]))
    return error


def controls(data):
    balance = 0
    reverse = 0
    for case in ("air", "loaded", "transparent"):
        z = matrix(data, case)
        accepted = [(z[3 * i + j] + z[3 * j + i].conjugate()) / 4 for i, j in PAIRS]
        total = [
            x + y
            for x, y in zip(
                matrix(data, case, "radiation"), matrix(data, case, "heat"), strict=True
            )
        ]
        balance = max(balance, relative(total, accepted))
        reverse = max(reverse, relative([z[3 * j + i] for i, j in PAIRS], z))
    flux = relative(matrix(data, "loaded", "flux"), matrix(data, "loaded", "heat"))
    air = matrix(data, "air")
    transparent = max(map(abs, difference(matrix(data, "transparent"), air)))
    delta = difference(matrix(data, "loaded"), air)
    factor = [jinc(r) / jinc(RADII[0]) for r in RADII]
    prediction = [delta[0] * factor[i] * factor[j] for i, j in PAIRS]
    return dict(
        balance=balance,
        flux=flux,
        transparent=transparent,
        radius=relative(delta, prediction),
        reciprocity=reverse,
    )


def main():
    errors = []

    def check(label, values, bounds, scale=1):
        print(f"{label:13}", " ".join(f"{key} {v:.4g}" for key, v in values.items()))
        for key, v in values.items():
            if not isfinite(v) or v > scale * bounds[key]:
                errors.append(f"{label} {key} exceeds {scale * bounds[key]}")

    limits = dict(ohms=0.003, dY=0.001, heat=0.002, arm=0.005, gap=0.005)
    base = observations(read("nominal"))
    for grid in ("rim", "spacing", "integration", "fine"):
        data = read(grid)
        check(grid, discrepancies(observations(data), base), limits, 0.5)
    data = read("fine")
    result = observations(data)
    if set(result[2]) != {"arm", "gap"}:
        raise ValueError("both cube results required")
    check("fine vs FEM", discrepancies(result, reference()), limits)
    check(
        "controls",
        controls(data),
        dict(balance=1e-8, flux=0.005, transparent=1e-4, radius=0.001, reciprocity=1e-8),
    )
    check("confined", dict(volts=confined_work(data)), dict(volts=1e-6))

    z, heat, cubes = result
    check("slope", dict(ohms=predict_radius(z)), dict(ohms=1e-6))
    derivative = [slope(0.5, z[i, 0.5]) / z[i, 0.5] ** 2 for i in (0, 1)]
    print(f"dΔY/db at 0.5 mm  {(derivative[0] - derivative[1]) * 1e6:.7f} µS/mm")
    for i, r in enumerate(RADII):
        direct = flatten(data["source"])[4 * i]
        skipped = 1 / (z[1, r] - direct) - 1 / (z[0, r] - direct)
        print(
            f"{r} mm  Z {z[0, r]:.7f} Ω  ΔZ {z[1, r] - z[0, r]:.8f} Ω  ΔY {change(z, r) * 1e6:.6f} µS"
        )
        print(f"  Direct source {direct:.7f} Ω  ΔY if dropped {skipped * 1e6:.8f} µS")
    print(f"Loaded heat at 1 V and b=0.5  {heat * 1e6:.7g} µW")
    for name, values in cubes.items():
        print(f"{name} dY/dχ and x slope at b=0.5", *values)
    shift = change(z, 0.75) / change(z, 0.25) - 1
    print(f"Relative change of ΔY between 0.25 and 0.75 mm  {abs(shift):.6%}")
    if errors:
        raise SystemExit("\n".join(errors))


if __name__ == "__main__":
    main()
