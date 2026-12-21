"""Replay the finite-jacket checks with the Python standard library."""

import csv
from math import isfinite
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
JACKET = HERE.parents[1] / "physics" / "jacket"


def read(folder, name):
    with (folder / (name + ".csv")).open(newline="") as data:
        return list(csv.DictReader(data))


def y(row, prefix=""):
    return complex(float(row[prefix + "G_mS"]), float(row[prefix + "B_mS"]))


def heat(row):
    return float(row["heat_mW"])


def check(folder):
    failures = []

    def test(name, error, threshold):
        print(f"{name:<45}  {error:.4g}  limit {threshold:g}")
        if not isfinite(error) or error > threshold:
            failures.append(name)

    def rel(name, value, reference, limit):
        test(name, abs(value / reference - 1), limit)

    def cases(part, count):
        rows = read(folder, part)
        data = {(r["case"], int(r["level"])): r for r in rows}
        if len(rows) != count or len(data) != count:
            raise ValueError(f"missing or duplicate rows in {part}")
        for row in rows:
            if not y(row).real > 2 * heat(row) >= 0 or not 0 <= float(row["residual"]) <= 1e-4:
                raise ValueError(f"invalid energy or residual in {row}")
        print(part, "maximum linear residual", max(float(r["residual"]) for r in rows))
        return data

    levels = cases("levels", 15)
    (fine,) = [
        r
        for r in read(JACKET, "convergence")
        if r["model"] == "finite FEM" and r["refinement"] == "1.4"
    ]
    rel("Flush admittance vs independent discretization", y(levels["flush", 2]), y(fine), 1e-3)
    (power,) = [r for r in read(JACKET, "power") if r["model"] == "finite"]
    loss = levels["lossy", 2]
    rel("Accepted power", y(loss).real / 2, float(power["accepted_mW"]), 0.003)
    rel("Absorption", heat(loss), heat(power), 0.003)
    rel("Transparent annulus", y(levels["transparent", 2]), y(levels["bare", 2]), 0.001)
    for label in ("bare", "transparent", "flush", "lossy"):
        rel(label + " Y, 2 to 3", y(levels[label, 2]), y(levels[label, 3]), 0.0005)
    rel("Lossy heat, 2 to 3", heat(loss), heat(levels["lossy", 3]), 0.0015)
    for label in ("corner", "degree", "absorber"):
        rel(label + " Y", y(levels[label, 2]), y(loss), 0.0005)
        rel(label + " heat", heat(levels[label, 2]), heat(loss), 0.0015)

    roots = cases("roots", 8)
    for label, model, tip, feed in (
        ("bare", "bare spectral", 0, 0),
        ("flush", "finite FEM", 0, 0),
        ("feed", "finite FEM", 0, 2),
        ("tips", "finite FEM", 4, 0),
    ):
        (ref,) = [
            r
            for r in read(JACKET, "resonance")
            if r["model"] == model
            and float(r["drive_mm"]) == 2
            and float(r["feed_stripped_mm"]) == feed
            and float(r["stripped_each_tip_mm"]) == tip
        ]
        a, b = roots[label, 2], roots[label, 3]
        if not float(a["left_B_mS"]) * float(a["right_B_mS"]) < 0:
            raise ValueError(f"no bracket for {label}")
        test(
            label + " crossing", abs(float(a["ratio"]) - float(ref["length_over_lambda"])), 0.00005
        )
        rel(label + " conductance", y(a).real, float(ref["G_mS"]), 0.002)
        test(label + " residual B/G", abs(y(a).imag / y(a).real), 0.0005)
        rel(label + " conductance, 2 to 3", y(a).real, y(b).real, 0.001)
        test(
            label + " crossing step, 2 to 3",
            abs(float(a["step_to_zero"]) - float(b["step_to_zero"])),
            0.000025,
        )

    slopes = {r["method"]: r for r in read(folder, "gradients")}

    def dy(method):
        return y(slopes[method], "d")

    def dh(method):
        return float(slopes[method]["d_heat_mW"])

    ref = complex(float(power["dG_deps_mS"]), float(power["dB_deps_mS"]))
    rel("Permittivity derivative", dy("forward_2") / (1 - 0.3j), ref, 0.003)
    for name, slope in (("Y", dy), ("heat", dh)):
        rel(name + " slope, 2 to 3", slope("forward_2"), slope("forward_3"), 0.0015)
        fd = (4 * slope("central_0.003") - slope("central_0.006")) / 3
        for mode in ("forward_2", "reverse"):
            rel(name + " derivative, " + mode + " vs differences", slope(mode), fd, 0.001)
    # Compare direct assembly with the archived contrast formulation,
    # preserving the early level-one records for both excitation types.
    spot = cases("spot", 3)
    old = {r["case"]: r for r in read(HERE, "levels") if r["level"] == "1"}
    for label in ("transparent", "lossy"):
        rel(label + " direct assembly, Y", y(spot[label, 1]), y(old[label]), 1e-6)
    test("Transparent heat (mW)", abs(heat(spot["transparent", 1])), 0)
    rel("Lossy direct assembly, heat", heat(spot["lossy", 1]), heat(old["lossy"]), 1e-6)
    (rod,) = [
        r
        for r in read(HERE.parent / "gap", "work-1")
        if r["case"] == "collar" and float(r["radius_mm"]) == 0.5
    ]
    collar = spot["collar", 1]
    ref = complex(float(rod["Y_S_re"]), float(rod["Y_S_im"])) * 1000
    rel("Collar direct assembly, Y", y(collar), ref, 1e-6)
    rel("Collar direct assembly, heat", heat(collar), float(rod["heat_W"]) * 1000, 1e-6)
    if failures:
        raise AssertionError(failures)


if __name__ == "__main__":
    check(Path(sys.argv[1]) if len(sys.argv) > 1 else HERE)
