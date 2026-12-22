"""Check the stored physical and numerical comparisons with standard Python."""

from argparse import ArgumentParser
import csv
import math
from pathlib import Path
from statistics import mean

HERE = Path(__file__).resolve().parent
ARCHIVE = (HERE / "predictions.csv", HERE / "controls.csv")
SENTINELS = (74, 295, 803)
REPEATS = ("cap", "cap_disk", "coarse_rule", "disk", "quadrature", "fine", "rings")


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def impedance(row, key="image"):
    return complex(float(row[f"{key}_R_ohm"]), float(row[f"{key}_X_ohm"]))


def _check(row, mhz):
    height, case = int(row["height_mm"]), row["case"]

    def require(ok, what):
        if not ok:
            raise ValueError(f"{case} {height} mm failed {what}")

    require(all(math.isfinite(float(v)) for k, v in row.items() if k != "case"), "finite values")
    require(float(row["MHz"]) == mhz, "measured frequency")
    count = 2 * round(height / 9.525 - 0.5) + 1
    require(math.isclose(float(row["span_mm"]), height / count, rel_tol=1e-13), "drive width")
    for k in ("image", "half", "double"):
        require(impedance(row, k).real > 0, "positive conductance")
    for k, limit in (("residual", 1e-7), ("reciprocity", 1e-4), ("balance", 1e-3)):
        require(0 <= float(row[k]) < limit, k)
    require(0 < float(row["below"]) < 1, "lower hemisphere power")

    # Count the two halves of each internal flux edge independently of the
    # solver. Mirror cuts, the outer rim and an open tube end have one half.
    width, sides, rings, body, foot = (
        int(row[k]) for k in ("divisions", "around", "rings", "axial", "foot")
    )
    require(min(width, sides, rings, body, foot) > 0, "positive grid sizes")
    require(width % 2 == sides % 8 == foot % 4 == 0, "aligned grid")
    q, m = width // 2, sides // 8
    intervals = rings + body + 2 * foot
    cap = int(case.startswith("cap"))
    faces = q**2 + m * (1 + 2 * intervals + cap)
    rim = 3 * q + 2 * (intervals + cap) + m * (1 - cap)
    require(2 * int(row["unknowns"]) == 3 * faces - rim, "sector edge count")
    return width, sides, rings, body, foot


def read(paths, *, nominal=False):
    measured = {int(r["height_mm"]): r for r in rows(HERE.parent / "york/table.csv")}
    values, mesh = {}, {}
    for path in paths:
        for row in rows(path):
            key = row["case"], int(row["height_mm"])
            if key[0] not in ("coarse", "coarse_disk", "square", *REPEATS):
                raise ValueError(f"unknown prediction {key}")
            if key in values:
                raise ValueError(f"duplicate prediction {key}")
            mesh[key] = _check(row, float(measured[key[1]]["MHz"]))
            values[key] = row
    required = {("square", h) for h in measured}
    if not nominal:
        required.update((case, h) for case in ("coarse", "coarse_disk") for h in measured)
        required.update((case, h) for case in ("cap", "cap_disk") for h in SENTINELS)
        required.add(("coarse_rule", 295))
    missing = required - values.keys()
    if missing:
        raise ValueError(f"missing calculations {sorted(missing)}")
    if nominal:
        return measured, values
    for h in measured:
        if not all(a < b for a, b in zip(mesh["coarse", h], mesh["square", h], strict=True)):
            raise ValueError(f"expected a finer square grid at {h} mm")
        if mesh["coarse", h] != mesh["coarse_disk", h]:
            raise ValueError(f"unmatched disk grid at {h} mm")
        for case in ("cap", "cap_disk", "coarse_rule"):
            if (case, h) in mesh and mesh[case, h] != mesh["coarse", h]:
                raise ValueError(f"unmatched {case} grid at {h} mm")
        for case in ("disk", "quadrature"):
            if (case, h) in mesh and mesh[case, h] != mesh["square", h]:
                raise ValueError(f"unmatched {case} grid at {h} mm")
    return measured, values


def compare(reference, candidate):
    """A fresh solve must reproduce all three complex impedances and the power split."""
    for key, row in reference.items():
        other = candidate[key]
        for quantity in ("image", "half", "double"):
            if abs(impedance(row, quantity) - impedance(other, quantity)) > 1e-5:
                raise ValueError(f"changed {quantity} impedance at {key}")
        if abs(float(row["below"]) - float(other["below"])) > 1e-6:
            raise ValueError(f"changed lower power fraction at {key}")


def report(measured, values):
    heights = sorted(measured)
    baseline = {
        int(r["x"]): r
        for r in rows(HERE.parent / "expanded/rods-modern.csv")
        if r["case"] == "york" and r["solver"] == "modern" and r["level"] == "2"
    }
    if any(float(baseline[h]["MHz"]) != float(measured[h]["MHz"]) for h in heights):
        raise ValueError("image reference frequency changed")
    image = {h: float(baseline[h]["real"]) for h in heights}
    disk = {
        int(r["height_mm"]): impedance(r)
        for r in rows(HERE.parent / "york/predictions.csv")
        if r["case"] == "area"
    }
    observed = {h: float(row["measured_image_R_ohm"]) for h, row in measured.items()}
    print("Height (mm)  MHz  measured R  infinite R  square R  square X  lower power (%)")
    for h in heights:
        r = values["square", h]
        z = impedance(r)
        print(
            f"{h:6d} {float(r['MHz']):10.2f} {observed[h]:9.2f} {image[h]:11.2f} "
            f"{z.real:10.2f} {z.imag:9.2f} {float(r['below']):10.2%}"
        )
    print("Mean absolute resistance error (ohm), shortest six / longest four / all twelve")
    groups = heights[:6], heights[-4:], heights
    for case in ("infinite", "square", "coarse", "coarse_disk", "disk", "coax_disk"):
        if case == "infinite":
            r = image
        elif case == "coax_disk":
            r = {h: disk[h].real for h in heights}
        elif all((case, h) in values for h in heights):
            r = {h: impedance(values[case, h]).real for h in heights}
        else:
            continue
        error = [mean(abs(r[h] - observed[h]) for h in group) for group in groups]
        print(case, *(f"{v:.3f}" for v in error))
    nominal = {h: impedance(values["square", h]) for h in heights}
    closer = sum(abs(nominal[h].real - observed[h]) < abs(image[h] - observed[h]) for h in heights)
    print(f"Square closer in R on {closer} of {len(heights)} rods")
    old_x = mean(abs(float(baseline[h]["imag"])) for h in heights)
    new_x = mean(abs(z.imag) for z in nominal.values())
    print(f"Mean |X| (ohm) infinite {old_x:.3f}, square {new_x:.3f}")
    print("Maximum complex impedance changes (ohm)")
    contrasts = {
        "coarse": "square",
        "fine": "square",
        "rings": "square",
        "quadrature": "square",
        "coarse_disk": "coarse",
        "cap": "coarse",
        "cap_disk": "coarse_disk",
        "coarse_rule": "coarse",
        "disk": "square",
        "coax_disk": "coarse_disk",
        "half": "square",
        "double": "square",
    }
    for case, model in contrasts.items():
        shifts = {}
        for h in heights:
            if (model, h) not in values:
                continue
            z = impedance(values[model, h])
            if case in ("half", "double"):
                shifts[h] = abs(impedance(values["square", h], case) - z)
            elif case == "coax_disk":
                shifts[h] = abs(disk[h] - z)
            elif (case, h) in values:
                shifts[h] = abs(impedance(values[case, h]) - z)
        if shifts:
            h = max(shifts, key=shifts.get)
            print(f"{case} vs {model} ({len(shifts)} rods) {shifts[h]:.5g} at {h} mm")
    for key in ("residual", "reciprocity", "balance"):
        print(
            f"Maximum {key} over {len(values)} cases {max(float(r[key]) for r in values.values()):.4g}"
        )


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("files", nargs="*", type=Path, help="compare regenerated CSVs to the archive")
    cli.add_argument(
        "--nominal", action="store_true", help="check only the twelve square solutions"
    )
    args = cli.parse_args()
    files = ARCHIVE[:1] if args.nominal else ARCHIVE
    measured, archive = read(files, nominal=args.nominal)
    if args.files:
        _, fresh = read(args.files, nominal=args.nominal)
        compare(archive, fresh)
        report(measured, fresh)
    else:
        report(measured, archive)


if __name__ == "__main__":
    main()
