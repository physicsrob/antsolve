"""Score recorded monopole impedances with the standard library."""

from argparse import ArgumentParser
from math import isclose, isfinite, pi, sqrt
from pathlib import Path
from statistics import mean

from ..expanded.pipes import observations
from ..paired.native import rows

HERE = Path(__file__).resolve().parent
VALIDATION = HERE.parent
LAB = VALIDATION.parents[1] / "experiments/lab"


def read(folder, name, count):
    values = {}
    residual, power = [], []
    for row in rows(folder / f"{name}.csv"):
        key = row["case"], float(row["station"]), float(row["screen_m"] or 0), int(row["level"])
        z = complex(float(row["R_ohm"]), float(row["X_ohm"]))
        if key in values or z.real <= 0 or not isfinite(abs(z)):
            raise ValueError((name, key, z))
        values[key] = z
        residual.append(float(row["residual"]))
        power.append(abs(float(row["power_defect"])))
    if len(values) != count or not all(0 <= r <= 1e-4 for r in residual):
        raise ValueError(f"missing or unresolved {name} solve")
    if not all(p <= 1e-3 for p in power):
        raise ValueError(f"unbalanced {name} power")
    print(f"{name} {count} solves, worst residual {max(residual):.4g}, power {max(power):.4g}")
    refinement = []
    for (case, station, screen, level), z in values.items():
        if level == 2:
            refinement.append(abs(z - values[case, station, screen, 1]))
    if refinement:
        print(f"{len(refinement)} refinements, largest monopole change {max(refinement):.6g} ohm")
    return values


def york(folder):
    data = read(folder, "york", 24)
    old = {
        (int(r["height_mm"]), r["case"]): complex(float(r["image_R_ohm"]), float(r["image_X_ohm"]))
        for r in rows(VALIDATION / "york/predictions.csv")
    }
    for name, screen in (("infinite", 0), ("area", 1.22 / sqrt(pi))):
        errors, shifts = [], []
        for r in rows(VALIDATION / "york/table.csv"):
            h = int(r["height_mm"])
            z = 2 * data["york", h, screen, 1]
            errors.append(abs(z.real - float(r["measured_image_R_ohm"])))
            shifts.append(abs(z - old[h, name]))
        print(
            f"{name} image R MAE all {mean(errors):.3f}, first 6 {mean(errors[:6]):.3f}, "
            f"last 4 {mean(errors[-4:]):.3f} ohm. Max change from earlier Z {max(shifts):.6g}"
        )


def hynes(folder):
    data = read(folder, "hynes", 8)
    measured = rows(LAB / "screen/measured.csv")
    if [int(r["radius_mm"]) for r in measured] != [100, 187, 300, 450]:
        raise ValueError("incomplete disk measurements")
    for level in (1, 2):
        for treatment in ("deembed", "raw", "reverse"):
            errors, magnitude = [], []
            for r in measured:
                disk = int(r["radius_mm"])
                z = data["hynes", disk, disk / 1000, level]
                observed = complex(float(r[f"{treatment}_R"]), float(r[f"{treatment}_X"]))
                errors.append(abs(z - observed))
                # Use the same analyzer reference for both. The physical
                # coax itself has a slightly different impedance.
                pred, obs = (abs((value - 50) / (value + 50)) for value in (z, observed))
                magnitude.append(abs(pred - obs))
                if treatment == "deembed":
                    print(f"{disk} mm, level {level} {z:.4f} vs {observed:.4f}")
            print(
                f"{treatment} mean |ΔZ| {mean(errors):.4f} ohm, "
                f"mean and max |S11| differences {mean(magnitude):.6f}, {max(magnitude):.6f}"
            )


def falling(samples):
    for (f, b), (g, c) in zip(samples, samples[1:]):
        if b > 0 > c:
            return f + (g - f) * b / (b - c)
    raise ValueError("missing falling susceptance crossing")


def belgrade(folder):
    data = read(folder, "belgrade", 32)
    seen = 0
    mesh = []
    zeros = []
    for state in ("bare", "coated"):
        measured, predicted, errors = [], [], []
        for r in rows(LAB / "belgrade/readings.csv"):
            if r["condition"] != state or r["quality"] != "clear":
                continue
            if float(r["f_lo_MHz"]) < 405 or float(r["f_hi_MHz"]) > 625:
                continue
            f, observed = float(r["f_MHz"]), float(r["Y_mS"])
            case = f"{state}_{r['component']}"
            y, fine = (1000 / data[case, f, 0, level] for level in (1, 2))
            mesh.append(abs(y - fine))
            if r["component"] == "B":
                measured.append((f, observed))
                predicted.append((f, y.imag))
            v = y.imag if r["component"] == "B" else y.real
            print(f"{case} {f} MHz {v:.3f} vs {observed:.2f} mS")
            errors.append(abs(v - observed))
            seen += 1
        zeros.append((falling(predicted), falling(measured)))
        print(
            f"{state} mean absolute discrepancy {mean(errors):.4f} mS, "
            f"sampled zero {zeros[-1][0]:.4f} vs {zeros[-1][1]:.4f} MHz"
        )
    if seen != 16:
        raise ValueError("incomplete marker comparison")
    (bare, observed_bare), (coated, observed_coated) = zeros
    print(f"Sampled drop {bare - coated:.4f} vs {observed_bare - observed_coated:.4f} MHz")
    print(f"Largest complex Y change on refinement {max(mesh):.6g} mS")


def brown(folder):
    data = read(folder, "brown", 50)
    fine = {
        (case, station, screen)
        for case, station in (("figure_5", 0.5), ("figure_5", 9), ("curve_a", 100))
        for screen in (0, 6 * 0.3048)
    }
    if {key[:3] for key in data if key[3] == 2} != fine:
        raise ValueError("unexpected Brown and Woodward refinement stations")
    gap = {
        (float(r["diameter"]), float(r["height"])): complex(float(r["R"]), float(r["X"]))
        for r in rows(VALIDATION / "expanded/pipes-default.csv")
        if r["role"] == "reading" and r["level"] == "1"
    }
    curves = {}
    for name, screen in (("gap", None), ("flange", 0), ("disk", 6 * 0.3048)):
        errors, reactive = [], []
        for d, h, measured in observations():
            case, station = ("curve_a", h) if measured is not None else ("figure_5", d)
            z = gap[d, h] if screen is None else data[case, station, screen, 1]
            if measured is None:
                reactive.append(z.imag)
            else:
                errors.append(abs(z - measured))
                if isclose(h, 100):
                    print(f"{name} A=100, D=20.6 {z:.4f} vs {measured:.4f} ohm")
        curves[name] = errors
        print(
            f"{name} curve A mean complex distance {mean(errors):.4f} ohm, "
            f"Fig. 5 X at measured heights {sum(x < 0 for x in reactive)} negative, "
            f"mean |X| {mean(map(abs, reactive)):.4f} ohm"
        )
    pairs = zip(curves["disk"], curves["flange"], strict=True)
    print(f"Disk closer than flange in {sum(a < b for a, b in pairs)} of 12 curve A readings")


if __name__ == "__main__":
    studies = {study.__name__: study for study in (york, hynes, belgrade, brown)}
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--folder", type=Path, default=HERE, help="directory containing predictions")
    cli.add_argument("--group", action="append", choices=studies)
    args = cli.parse_args()
    for name in args.group or studies:
        studies[name](args.folder)
