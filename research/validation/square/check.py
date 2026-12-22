"""Check the stored physical and numerical comparisons with standard Python."""

from argparse import ArgumentParser
import csv
import math
from pathlib import Path
from statistics import mean

from .cases import ARCHIVED, CASES, heights as case_heights

HERE = Path(__file__).resolve().parent
ARCHIVE = (HERE / "predictions.csv", HERE / "controls.csv")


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
            if key[0] not in CASES:
                raise ValueError(f"unknown prediction {key}")
            if key in values:
                raise ValueError(f"duplicate prediction {key}")
            mesh[key] = _check(row, float(measured[key[1]]["MHz"]))
            values[key] = row
    cases = ("square",) if nominal else ARCHIVED
    required = {(case, h) for case in cases for h in case_heights(case, measured)}
    missing = required - values.keys()
    if missing:
        raise ValueError(f"missing calculations {sorted(missing)}")
    if nominal:
        return measured, values
    for h in measured:
        coarse = {
            mesh[case, h]
            for case in ("coarse", "coarse_disk", "cap", "cap_disk", "coarse_rule")
            if (case, h) in mesh
        }
        if len(coarse) != 1:
            raise ValueError(f"unmatched coarse grid at {h} mm")
        nominal_mesh = mesh["square", h]
        if not all(a < b for a, b in zip(coarse.pop(), nominal_mesh, strict=True)):
            raise ValueError(f"expected a finer square grid at {h} mm")
        if ("fine", h) in mesh and not all(
            a < b for a, b in zip(nominal_mesh, mesh["fine", h], strict=True)
        ):
            raise ValueError(f"expected further refinement at {h} mm")
        for case in ("disk", "quadrature"):
            if (case, h) in mesh and mesh[case, h] != nominal_mesh:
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
        for r in rows(HERE.parent / "expanded/rods-default.csv")
        if r["case"] == "york" and r["solver"] == "default" and r["level"] == "2"
    }
    coax = {
        int(r["height_mm"]): r
        for r in rows(HERE.parent / "york/predictions.csv")
        if r["case"] == "area"
    }
    for label, reference in (("image", baseline), ("disk", coax)):
        if any(float(reference[h]["MHz"]) != float(measured[h]["MHz"]) for h in heights):
            raise ValueError(f"{label} reference frequency changed")
    image = {h: float(baseline[h]["real"]) for h in heights}
    disk = {h: impedance(coax[h]) for h in heights}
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
    if all(("coarse", h) in values and ("coarse_disk", h) in values for h in heights):
        print("Changes from the coarse square (ohm)")
        print("Height (mm)   nominal minus coarse  |change|    disk minus square  |change|")
        for h in heights:
            base = impedance(values["coarse", h])
            refinement = nominal[h] - base
            rim = impedance(values["coarse_disk", h]) - base
            print(f"{h:6d} {refinement:+24.4f} {abs(refinement):9.5f} {rim:+20.4f} {abs(rim):9.5f}")
    print("Maximum complex impedance changes (ohm)")
    contrasts = {
        "coarse": "square",
        "fine": "square",
        "rings": "square",
        "quadrature": "square",
        "coarse_disk": "coarse",
        "cap": "coarse",
        "cap_disk": "cap",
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
            count = "1 rod" if len(shifts) == 1 else f"{len(shifts)} rods"
            print(f"{case} vs {model} ({count}) {shifts[h]:.5g} at {h} mm")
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
