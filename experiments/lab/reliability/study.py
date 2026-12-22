"""Exercise the installed refinement comparison on previously recorded solves."""

import csv
import json
from pathlib import Path

from antsolve.solvers.refinement import RefinementSample, Tolerance, check_refinement
from ...field.wall.control import reference

EXPERIMENTS = Path(__file__).resolve().parents[2]
FIELD = EXPERIMENTS / "field"


def compare(samples, limits):
    report = check_refinement(samples, tolerances=limits)
    print(report.samples[0].setup)
    print("Levels", *(row.level for row in report.samples))
    for name, steps in report.changes.items():
        print(name, *(f"{s.relative:.5%}" for s in steps), "met", name not in report.unresolved)
        for step in steps:
            if step.sign_change:
                print(f"  sign reversal {step.before} → {step.after}, change {step.delta:+.7g}")
    return report


def phasor(row, key):
    return complex(float(row[key + "_re"]), float(row[key + "_im"]))


def panel(names):
    # Use half of the independent wall comparison limits and minimum scales.
    limits = {
        "loaded_ohm": Tolerance(relative=0.005, absolute=5e-5),
        "shift_ohm": Tolerance(relative=0.005, absolute=5e-5),
        "motion_ohm_m": Tolerance(relative=0.015, absolute=1.5e-3),
        "heat_W": Tolerance(relative=0.005, absolute=5e-12),
    }
    rows, baseline = [], None
    for name in names:
        with (FIELD / "panel" / f"{name}.csv").open(newline="") as stream:
            (row,) = csv.DictReader(stream)
        assert row["refinement"] == name
        bare = phasor(row, "air_Z")
        shift = phasor(row, "dZ")
        if baseline is None:
            baseline = bare
        assert baseline == bare
        rows.append(
            RefinementSample(
                int(row["unknowns"]),
                setup="Doublet at 7.1 MHz, 1 V, free space, 4−0.2j wall 200 mm from line",
                values={
                    "loaded_ohm": bare + shift,
                    "shift_ohm": shift,
                    "motion_ohm_m": phasor(row, "dy_Z"),
                    "heat_W": float(row["heat_W"]),
                },
            )
        )
    return compare(rows, limits)


def quadrature(hz):
    results = json.loads((FIELD / "low" / "results.json").read_text())
    rows = []
    for order in (8, 12, 16):
        (record,) = (r for r in results[str(order)] if r["hz"] == hz)
        assert record["order"] == order and record["counts"] == [4, 1, 8]
        slope = complex(*record["original"]["material"])
        rows.append(
            RefinementSample(
                order,
                setup=f"4 × 1 × 8 wall in air, 1 V/m TEM illumination at {hz:g} Hz",
                values={"slope_VA": slope, "real_VA": slope.real, "imag_VA": slope.imag},
            )
        )
    limit = Tolerance(relative=0.01, absolute=0.5e-9)
    report = compare(rows, {name: limit for name in rows[0].values})
    exact = reference(hz)[0]
    finest = rows[-1].values["slope_VA"]
    print("Imaginary slope [nVA]", *(1e9 * s.values["imag_VA"] for s in rows))
    print("Reference [nVA]", exact.imag * 1e9, "finest error", f"{abs(finest / exact - 1):.4%}")
    assert abs(finest / exact - 1) > 0.07
    return report


def feeder():
    path = EXPERIMENTS / "assembly" / "route" / "local" / "rings.csv"
    with path.open(newline="") as stream:
        selected = {
            r["grid"]: float(r["cos_re_Vm"])
            for r in csv.DictReader(stream)
            if r["leg"] == "plus" and float(r["z_m"]) == 13.875 and int(r["angles"]) == 12
        }
    rows = [
        RefinementSample(
            level,
            setup="Mast 50 mm away, 1 V at 7.1 MHz, positive leg at 13.875 m",
            values={"hoop_projection_V_m": selected[key]},
        )
        for level, key in enumerate(("wire_axial", "fine", "wire_finer"), start=1)
    ]
    report = compare(rows, {"hoop_projection_V_m": Tolerance(absolute=1e-3, relative=0.05)})
    steps = report.changes["hoop_projection_V_m"]
    assert all(s.sign_change and not s.met for s in steps)
    a, b, c = (s.values["hoop_projection_V_m"] for s in rows)
    print("Real projection [mV/m]", *(1000 * v for v in (a, b, c)))
    print("Endpoint change", f"{abs(c - a) / max(abs(a), abs(c)):.5%}")
    assert abs(c - a) / max(abs(a), abs(c)) < 0.02


def main():
    uniform = panel(("first", "medium", "long"))
    centered = panel(("center", "center8", "center10"))
    assert uniform.unresolved == ("shift_ohm", "motion_ohm_m", "heat_W")
    assert centered.unresolved == ("heat_W",)
    assert [s.met for s in centered.changes["heat_W"]] == [False, True]
    low = quadrature(71e3)
    assert low.unresolved == ("slope_VA", "imag_VA")
    assert low.changes["imag_VA"][0].sign_change
    near_null = low.changes["real_VA"][0]
    assert near_null.sign_change and near_null.relative > 1 and near_null.met
    assert quadrature(7.1e6).met
    feeder()


if __name__ == "__main__":
    main()
