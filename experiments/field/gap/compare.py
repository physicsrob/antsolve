"""Replay terminal and material tests from stored results, standard library only."""

import csv
from math import exp, isfinite, log, pi
from pathlib import Path

from experiments.assembly.feed.compare import jinc, observations, read, slope


HERE = Path(__file__).resolve().parent
RADII = (0.25, 0.5, 0.75, 1.0)


def pair(row, key):
    return complex(float(row[key + "_re"]), float(row[key + "_im"]))


def transfer(z, b, target):
    """Move only the injection radius using the exact derivative in Ω/mm."""
    # Use log radius as the independent variable. The leading 1/b
    # slope then becomes constant even when varying b by many decades.
    h = log(target / b) / 512
    for i in range(512):
        x, m, y = b * exp(i * h), b * exp((i + 0.5) * h), b * exp((i + 1) * h)
        k1 = x * slope(x, z)
        k2 = m * slope(m, z + h * k1 / 2)
        k3 = m * slope(m, z + h * k2 / 2)
        k4 = y * slope(y, z + h * k3)
        z += h * (k1 + 2 * k2 + 2 * k3 + k4) / 6
    return z


def reference():
    direct, heat, _ = observations(read("fine"))
    z = {(case, b): direct[i, b] for i, case in enumerate(("air", "collar")) for b in RADII[:3]}
    for case in ("air", "collar"):
        z[case, 1.0] = transfer(z[case, 0.75], 0.75, 1.0)
    z["bare", 0.5] = z["air", 0.5]
    derivative = {}
    with (HERE.parents[1] / "physics/feed/dynamic.csv").open() as f:
        for row in csv.DictReader(f):
            if row["grid"] != "base":
                continue
            if row["kind"] == "open" and row["mhz"] == "299.792458":
                z["span", 0.0] = pair(row, "Z_ohm")
            if row["kind"] == "rods" and row["gap"] == "2" and row["mhz"] == "285":
                derivative[int(row["collar"])] = pair(row, "dY_dcollar_S") * (0.6 - 0.8j)
    return z, heat, derivative


def from_rim(b, rim_z):
    """Predict a radius-b source voltage using the full face as test.

    The difference of the two test currents below has no exterior
    field. Its work is purely local and independent of the collar.
    Lengths in millimetres, source current 1 A.
    """
    ratio = jinc(b) / jinc(1.0)
    k = 2 * pi * 285e6 / 299.8e9
    area = 0.0
    # Integrate in r/b inside the source and log(r/b) outside.
    n = 1024
    width = -log(b)
    for i in range(n + 1):
        t = i / n
        weight = (1 if i in (0, n) else 2 + 2 * (i % 2)) / (3 * n)
        for r, jac in ((b * t, b), (b * exp(width * t), width * b * exp(width * t))):
            if not r or not jac:
                continue
            x = k * r
            j0 = 1 - x * x / 4 + x**4 / 64 - x**6 / 2304
            s = min(r, b)
            test = (s / b) ** 2 * jinc(s)
            confined = test - ratio * r * r * jinc(r)
            area += weight * jac * confined * test / (r * j0 * j0)
    return ratio * rim_z + 1j * 376.73 * k * 2 / (2 * pi) * area


def conditioning(reference_z):
    """Replay the unguarded first results, including two unresolved radii."""
    with (HERE / "conditioning-1.csv").open() as f:
        for row in csv.DictReader(f):
            b = float(row["radius_mm"])
            expected = transfer(reference_z["air", 0.25], 0.25, b)
            direct = 1 / pair(row, "Y_S")
            alternate = from_rim(b, pair(row, "rim"))
            print(
                f"{b:g} mm  direct {abs(direct / expected - 1):.5g}  "
                f"rim {abs(alternate / expected - 1):.5g}  "
                f"work disagreement {abs(alternate / direct - 1):.5g}"
            )


def work(level):
    z, heat, errors = {}, None, {"work": [], "profile": [], "rim_ohm": []}
    with (HERE / f"work-{level}.csv").open() as f:
        for row in csv.DictReader(f):
            case, b = row["case"], float(row["radius_mm"])
            z[case, b] = 1 / pair(row, "Y_S")
            if case == "collar" and b == 0.5:
                heat = float(row["heat_W"])
            errors["work"].append(float(row["work_error"]))
            if b:
                errors["profile"].append(float(row["profile"]))
                errors["rim_ohm"].append(abs(from_rim(b, pair(row, "rim")) - z[case, b]))
    return z, heat, {key: max(values) for key, values in errors.items()}


def delta(z, b, omit=False):
    # In the Q equation the direct term is purely reactive. Dropping
    # it leaves the real input power for an imposed ampere unchanged.
    factor = 2j * pi * (6.283185308 * 285 / 299.8) / 376.73
    direct = 2 * 0.002 / ((b * 0.001) ** 2 * factor) if omit else 0j
    return 1 / (z["collar", b] - direct) - 1 / (z["air", b] - direct)


def discrepancy(z, heat, ref, heat_ref):
    def swing(data):
        return delta(data, 0.75) - delta(data, 0.25)

    return dict(
        Z=max(abs(z[key] / value - 1) for key, value in ref.items()),
        dY=max(abs(delta(z, b) / delta(ref, b) - 1) for b in RADII),
        swing=abs(swing(z) / swing(ref) - 1),
        heat=abs(heat / heat_ref - 1),
    )


def material(level):
    with (HERE / f"material-{level}.csv").open() as f:
        return {int(row["loaded"]): row for row in csv.DictReader(f)}


def main():
    reference_z, reference_heat, slopes = reference()
    limits = dict(
        Z=0.01,
        dY=0.01,
        swing=0.03,
        heat=0.01,
        work=1e-8,
        slope=0.01,
        fd=0.01,
        reverse=1e-7,
        profile=1e-4,
        rim_ohm=0.001,
    )
    failed = []

    def report(label, values, multiplier=1):
        print(f"{label:22}", " ".join(f"{key} {x:.4g}" for key, x in values.items()))
        for key, x in values.items():
            if not isfinite(x) or x > multiplier * limits[key]:
                failed.append(label + " " + key)

    for level in (1, 2, 3):
        z, h, w = work(level)
        report(f"work {level}", dict(**discrepancy(z, h, reference_z, reference_heat), **w))
    previous, previous_heat, _ = work(2)
    report("work 2 to 3", discrepancy(previous, previous_heat, z, h), 0.5)
    for b in RADII:
        print(f"{b:.2f} mm  bare Z {z['air', b]:.7f} Ω  ΔY {1e6 * delta(z, b):.6f} µS")
    print(f"0.25 to 0.75 mm  relative change in ΔY {abs(delta(z, 0.75) / delta(z, 0.25) - 1):.6%}")
    print(f"No direct term at 0.50 mm  ΔY {1e6 * delta(z, 0.5, omit=True):.9f} µS")
    conditioning(reference_z)
    earlier = None
    for level in (1, 2):
        rows = material(level)
        values = {}
        for loaded in (0, 1):
            row = rows[loaded]
            values[loaded] = pair(row, "Y_jvp")
            ratios = [pair(row, name + "_jvp") / pair(row, name + "_fd") for name in ("Y", "probe")]
            ratios.append(float(row["heat_jvp"]) / float(row["heat_fd"]))
            report(
                f"material {level} loaded {loaded}",
                dict(
                    slope=abs(values[loaded] / slopes[loaded] - 1),
                    fd=max(abs(v - 1) for v in ratios),
                    reverse=abs(float(row["reverse"]) / float(row["forward"]) - 1),
                ),
            )
        if earlier is not None:
            report(
                "material 1 to 2",
                dict(slope=max(abs(earlier[i] / values[i] - 1) for i in (0, 1))),
                0.5,
            )
        earlier = values
    if failed:
        raise SystemExit("Outside comparison limits: " + ", ".join(failed))


if __name__ == "__main__":
    main()
