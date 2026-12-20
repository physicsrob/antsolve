"""Recompute the saved physics comparisons using only the Python standard library.

This audits the tables. Run make test-joint for the live numerical tests.
"""

from math import hypot, isclose
from pathlib import Path

from . import compare
from .air.study import recorded
from .figure import FILE, diagram
from .offset import assess
from .solid.compare import number
from .wire_modes.compare import compare as differences

HERE = Path(__file__).resolve().parent


def read(name):
    return compare.read(HERE / name)


def require(ok, description):
    if not ok:
        raise AssertionError(description)


def metal():
    tubes = read("tube/isolated.csv")
    (ref,) = [
        r
        for r in read("../physics/cube/bare.csv")
        if (r["method"], r["modes_or_cuts"], r["gap_mm"], r["center_z_mm"], r["f_hz"])
        == ("tube", "1024", "34", "155", "299792458")
    ]
    z = complex(float(ref["Z_ohm_real"]), float(ref["Z_ohm_imag"]))
    require(len(tubes) == 4, "missing isolated tube meshes")
    for r in tubes:
        measured = complex(float(r["r_ohm"]), float(r["x_ohm"]))
        expected = 100 * abs(measured / z - 1)
        require(isclose(expected, float(r["cylinder_difference_pct"])), "tube impedance")
    disks = read("metal/disk.csv")
    require(len(disks) == 3, "missing disk meshes")
    for r in disks:
        left, right = float(r["q_lower"]), float(r["q_upper"])
        require(isclose((left + right) / 2, float(r["q"])), "disk coefficient")
        require(isclose((right - left) / 0.00012, float(r["dq_da"])), "disk derivative")
        require(0 <= float(r["power_rel"]) < 1e-7, "disk power")
    for metric, limit in (("q_rel", 0.01), ("slope_rel", 0.02)):
        a, b, c = [abs(float(r[metric])) for r in disks]
        require(c < b < a and c < limit, f"disk convergence for {metric}")
    print("Isolated tube and disk checks reproduced")


def reflector():
    data = read("metal/hoverman.csv")
    require([int(r["cells"]) for r in data] == [8, 16, 24], "missing reflector grids")
    for r in data:
        z = complex(float(r["r_ohm"]), float(r["x_ohm"]))
        watts = float(r["air_w"])
        work = float(r["accepted_w"])
        require(isclose((0.5 / z).real, work) and abs(watts / work - 1) < 0.001, "plate power")
        parts = (float(r[k]) for k in ("wire_w", "sheet_w", "interference_w"))
        require(isclose(sum(parts), watts), "plate interference")
        keys = ("theta_re_v", "theta_im_v", "phi_re_v", "phi_im_v")
        tx = [float(r["tx_" + k]) for k in keys]
        rx = [float(r["rx_" + k]) for k in keys]
        error = hypot(*(a - b for a, b in zip(tx, rx, strict=True))) / hypot(*tx)
        require(error < 1e-10 and isclose(error, float(r["rx_rel"]), abs_tol=1e-15), "reception")
    print("Public reflector power, interference and complex reception reproduced")


def sphere():
    rows = read("solid/sphere.csv")
    keys = {(r["level"], r["match"], r["eps"], r["loss"], r["case"]) for r in rows}
    require(len(keys) == len(rows) == 100, "missing sphere cases")
    fine = [r for r in rows if r["level"] == "4" and r["match"] == "1"]
    require(len(fine) == 30, "missing sphere refinements")
    errors = {}
    for field in ("value", "slope", "distance"):
        target = "mie" if field == "value" else "mie_" + field
        values = [(number(r, field), number(r, target)) for r in fine if r[field + "_re"] != ""]
        # Keep effects that vanish by symmetry or at zero contrast separate.
        errors[field] = max(abs(a / b - 1) for a, b in values if abs(b) > 1e-8)
        require(any(abs(b) <= 1e-8 for _, b in values), f"missing sphere null for {field}")
    print("Sphere maximum relative differences for nonzero signals")
    for name, err in errors.items():
        print(f"  {name} {err:.4%}")


def fields_and_power():
    limits = {
        r["check"]: float(r["rel_error"]) for r in read("fields/limits.csv") if not r["radius_m"]
    }
    for name in ("electric_extrapolated", "magnetic_extrapolated", "receive"):
        require(0 <= limits[name] < 1e-8, f"independent field test {name}")
    require(limits["wrong_sign"] > 1, "reversing the magnetic sign should be detectable")
    rows = read("power/leakage.csv")
    require(len(rows) == 10, "missing power controls")
    for r in rows:
        residual = float(r["residual_W"])
        scattered = float(r["scattered_W"])
        require(isclose(float(r["extinction_W"]) - scattered, residual), "apparent heat")
        if float(r["loss"]) == 0:
            require(isclose(residual, float(r["leakage_W"]), abs_tol=1e-11), "lossless leakage")
        if int(r["mutual_order"]) == 10:
            require(isclose(residual, float(r["inward18_W"]), abs_tol=1e-11), "inward flux")
    print("Field signs, heat and lossless leakage reproduced")


def close_wires():
    (circle,) = [
        r
        for r in read("wire_modes/circular.csv")
        if r["drive"] == "opposite" and r["level"] == "64" and r["order"] == "14"
    ]
    rows = {
        int(r["order"]): r
        for r in read("wire_modes/faceted.csv")
        if r["drive"] == "opposite" and r["around"] == "12"
    }
    value, slope = differences(rows[3], rows[6])
    _, contour = differences(rows[6], circle)
    require(value < 1 < slope < contour, "check the close-pair resolution tests")
    print(f"Close pair, order three discrepancy {value:.2f}% in Y and {slope:.2f}% in dY")
    print(f"Close pair, unrestricted polygon vs cylinder {contour:.2f}% in dY")


def tilted():
    report = assess.report()
    require(report == (assess.HERE / "comparison.csv").read_text(), "tilted wire evidence")
    rows = read("offset/comparison.csv")
    require(len(rows) == 4 and all(r["decision"] == "agree" for r in rows), "tilted wire")
    print("Tilted wire, all four quantities within comparison and mesh limits")


def air():
    data = recorded()
    for measured, saved in zip(data, read("air/comparison.csv"), strict=True):
        require(measured["status"] == "pass" and measured.keys() == saved.keys(), "air study")
        for key, value in measured.items():
            if isinstance(value, str):
                require(saved[key] == value, f"air decision {key}")
            else:
                require(isclose(value, float(saved[key]), abs_tol=1e-12), f"air comparison {key}")
        print(
            f"Air {measured['quantity']} discrepancy {measured['error_pct']:.4f}%"
            f" and combined spread {measured['combined_pct']:.4f}%"
        )


def main():
    require(diagram() == FILE.read_text(encoding="utf-8"), "placement figure")
    metal()
    reflector()
    sphere()
    fields_and_power()
    close_wires()
    tilted()
    air()
    compare.evaluate()


if __name__ == "__main__":
    main()
