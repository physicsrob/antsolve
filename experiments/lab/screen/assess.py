"""Standard-library replay of disk, aperture, power and numerical comparisons."""

from argparse import ArgumentParser
from cmath import phase
from math import degrees, isfinite, sqrt
from pathlib import Path

from experiments.lab.delta.curves import Curve, read
from experiments.lab.fixture import check as plots

from .curve import GRID, PLOTS, RADII, SCALE, value

HERE = Path(__file__).resolve().parent


def inspect_power(rows):
    for row in rows:
        supplied, upper, lower, error, residual = (
            float(row[field])
            for field in ("accepted_mW", "upper_mW", "lower_mW", "balance", "residual")
        )
        if not all(isfinite(x) for x in (supplied, upper, lower, error, residual, abs(value(row)))):
            raise ValueError("nonfinite field or power")
        if min(supplied, upper) <= 0 or lower < 0 or residual > 1e-5:
            raise ValueError("check supplied and outgoing power or linear solution")
        if abs((upper + lower) / supplied - 1 - error) > 1e-12:
            raise ValueError("power mismatch")
    print(
        f"{len(rows)} solves, max absolute power discrepancy "
        f"{max(abs(float(r['balance'])) for r in rows) * 100:.5f}%, "
        f"max relative linear residual {max(float(r['residual']) for r in rows):.3g}"
    )


def tracks(rows):
    curves = {}
    for radius in RADII:
        cases = ("image", "disk", "shield") if radius == RADII[0] else ("image", "disk")
        for case in cases:
            points = {
                float(row["x"]): value(row)
                for row in rows
                if row["kind"] == "sample"
                and float(row["radius_mm"]) == radius
                and row["case"] == case
            }
            if sorted(points) != list(GRID):
                raise ValueError("incomplete sweep")
            curves[radius, case] = Curve(points)
    return curves


def direct(curves, rows):
    errors, zeros = [], []
    for row in rows:
        if row["kind"] == "sample":
            continue
        x = float(row["x"])
        curve = curves[float(row["radius_mm"]), row["case"]]
        errors.append(abs(curve(x) - value(row)))
        if row["kind"] == "crossing":
            if abs(x - curve.crossing()) > 1e-12:
                raise ValueError("wrong direct crossing")
            zeros.append(abs(value(row).imag / curve.slope(x).imag))
        elif row["kind"] != "reading" or x not in PLOTS:
            raise ValueError("unexpected direct check")
    if len(errors) != 13 or len(zeros) != 7:
        raise ValueError("expected seven crossings and six graph checks")
    print(
        f"Direct vs interpolation max {max(errors):.5g} mS, "
        f"max crossing B residual divided by slope {max(zeros):.4g} x"
    )


def compare(curves):
    print("radius mm, case, B-zero x and MHz, shift MHz, G at zero, peak G, B at graph zeroes (mS)")
    for (r, case), curve in curves.items():
        x = curve.crossing()
        shift = (x - curves[r, "image"].crossing()) * SCALE
        print(
            f"{r:5.1f} {case:6} {x:.8f} {SCALE * x:.4f} {shift:+.4f} "
            f"{curve(x).real:.5f} {curve(curve.peak()).real:.5f}",
            *(f"{curve(y).imag:+.5f}" for y in PLOTS),
        )
    print("Disk minus image. ΔY mS, ΔZ Ω, phase rotation of ΔZ vs round trip")
    for radius in RADII:
        disk, image = curves[radius, "disk"], curves[radius, "image"]
        dz = {x: 1000 / disk(x) - 1000 / image(x) for x in GRID}
        dy = {x: disk(x) - image(x) for x in GRID}
        change = sum(degrees(phase(dz[b] / dz[a])) for a, b in zip(GRID, GRID[1:]))
        predicted = -720 * radius / 203.2 * (GRID[-1] - GRID[0])
        print(
            f"R={radius}  {change:.2f}° vs {predicted:.2f}°  "
            f"max |ΔY|={max(map(abs, dy.values())):.4f} mS"
        )
        for x in (0.36, 0.40, 0.42, 0.43, 0.46, 0.51):
            print(f"{x:.2f} {dy[x]:+.5f} {dz[x]:+.5f}")
    disk, cable = curves[RADII[0], "disk"], curves[RADII[0], "shield"]
    print(
        f"Exterior max |ΔY|={max(abs(cable(x) - disk(x)) for x in GRID):.5f} mS, "
        f"shift={(cable.crossing() - disk.crossing()) * SCALE:.5f} MHz"
    )


def comparison_boxes(curves):
    print("Graph comparisons at each marker's own x, RMS mS then overlapping boxes")
    for name in ("burke", "jiao"):
        points = [
            p
            for p in plots.read(plots.HERE / f"{name}.csv")
            if GRID[0] <= p.x - p.dx and p.x + p.dx <= GRID[-1]
        ]
        for (r, case), curve in curves.items():
            if case == "image" and r != RADII[0]:
                continue
            errors = []
            overlap = 0
            for p in points:
                result = curve(p.x)
                errors.append((result.real if p.part == "G" else result.imag) - p.y)
                lo, hi = curve.box(p.x - p.dx, p.x + p.dx, extra=0.05)[p.part]
                overlap += lo <= p.y + p.dy and hi >= p.y - p.dy
            rms = sqrt(sum(e**2 for e in errors) / len(points))
            print(f"{name} {r:.1f} {case:6} {rms:.4f} {overlap}/{len(points)}")


def controls(curves, rows, coax):
    controls = {
        (r["test"], float(r["radius_mm"]), r["case"], float(r["x"])): value(r) for r in rows
    }
    if len(controls) != 22:
        raise ValueError("incomplete controls")
    lookup = {
        (row["case"], float(row["x"])): value(row)
        for part in ("screen", "curves")
        for row in read(coax / f"{part}.csv")
    }
    mismatch = max(
        abs(curves[r, "image"](x) - lookup["continuation", x]) for r in RADII for x in GRID
    )
    print(f"Infinite image vs coax max difference {mismatch:.5g} mS")
    for name in ("mesh", "boundary", "narrow", "wide"):
        error, delta = [], []
        for (test, r, case, x), y in controls.items():
            if name != test:
                continue
            reference = curves[r, case](x)
            error.append(abs(y - reference))
            if case != "image":
                change = y - controls[test, r, "image", x]
                delta.append(abs(change - (reference - curves[r, "image"](x))))
                if name in ("narrow", "wide"):
                    print(f"{name} x={x:.2f} ΔY={change:+.6f} mS")
            elif name in ("narrow", "wide") and abs(y - lookup[name, x]) > 0.05:
                raise ValueError("feed mismatch against the aperture study")
        print(f"{name} max change in Y and disk effect {max(error):.6g} {max(delta):.6g} mS")
    for r in rows:
        if r["case"] == "shield":
            ratio = complex(float(r["return_re"]), float(r["return_im"]))
            print(f"{r['test']} exterior/port={ratio:+.6f} magnitude {abs(ratio):.6f}")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--folder", type=Path, default=HERE)
    parser.add_argument("--coax", type=Path, default=HERE.parent / "coax")
    args = parser.parse_args()
    rows = read(args.folder / "sweep.csv")
    extra = read(args.folder / "controls.csv")
    if len(rows) != 125:
        raise ValueError("expected 112 sweep samples plus 13 direct checks")
    inspect_power(rows)
    inspect_power(extra)
    curves = tracks(rows)
    direct(curves, rows)
    compare(curves)
    comparison_boxes(curves)
    controls(curves, extra, args.coax)


if __name__ == "__main__":
    main()
