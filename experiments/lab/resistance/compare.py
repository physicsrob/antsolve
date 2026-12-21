"""Replay field, material and graph checks. Uses only the standard library."""

import argparse
import csv
from math import isfinite, sqrt
from pathlib import Path
from statistics import mean

from ..delta.curves import CENTRE, MHZ, Curve, admittance, read

HERE = Path(__file__).resolve().parent
PROBE = 0.422578
CASES = ("sheet", "rod", "copper", "double", "loss", "debye", "both", "low", "high")


def require(ok, label):
    if not ok:
        raise ValueError(label)


def collection(name):
    out = {}
    for row in read(HERE / f"{name}.csv"):
        key = (row["case"], float(row["x"]))
        require(
            key not in out and all(isfinite(float(v)) for k, v in row.items() if k != "case" and v),
            "invalid solver record",
        )
        out[key] = row
    return out


def graph_cases(curves, scores):
    # Preserve the two figure readings separately. Both use the same
    # 0.315 mm metal radius in this experiment.
    rows = []
    for figure in ("jiao", "miller_burke"):
        selected = []
        for r in read(HERE.parent / "fixture" / f"{figure}.csv"):
            x, dx = float(r["length_over_lambda"]), float(r["dx"])
            if x - dx < CENTRE[0] or x + dx > CENTRE[1]:
                continue
            target, dy = float(r["read_mS"]), float(r["dy_mS"])
            part = r["component"]
            item = dict(plot=figure, component=part, x=x, read_mS=target)
            for name, curve in curves.items():
                predicted = curve(x)
                lo, hi = curve.box(x - dx, x + dx)[part]
                item[name] = (predicted.real if part == "G" else predicted.imag) - target
                item[name + "_miss"] = max(0.0, lo - target - dy, target - dy - hi)
            selected.append(item)
        require(len(selected) == (14 if figure == "jiao" else 16), "reading count")
        rows += selected
        for name, score in scores.items():
            score[figure + "_misses"] = sum(r[name + "_miss"] > 0 for r in selected)
            for part in ("G", "B"):
                score[figure + "_" + part + "_rms_mS"] = sqrt(
                    mean(r[name] ** 2 for r in selected if r["component"] == part)
                )
    return rows


def compare(curves):
    nominal = curves["rod"].crossing()
    summary = {}
    for name, c in curves.items():
        x = c.crossing()
        summary[name] = dict(
            case=name,
            x=x,
            MHz=x * MHZ,
            shift_kHz=(x - nominal) * MHZ * 1000,
            G_at_B0_mS=c(x).real,
            peak_mS=c(c.peak()).real,
        )
    residuals = graph_cases(curves, summary)
    for s in summary.values():
        print(
            f"{s['case']:8} {s['MHz']:9.4f} MHz  {s['shift_kHz']:+8.2f} kHz  "
            f"G {s['G_at_B0_mS']:.4f} mS  "
            f"Jiao {s['jiao_G_rms_mS']:.3f} {s['jiao_B_rms_mS']:.3f} {s['jiao_misses']}  "
            f"M&B {s['miller_burke_G_rms_mS']:.3f} {s['miller_burke_B_rms_mS']:.3f} "
            f"{s['miller_burke_misses']}"
        )
    return list(summary.values()), residuals


def materials():
    rows = read(HERE / "metal.csv")
    ode = max(float(r["radial_error"]) for r in rows)
    require(len(rows) == 9 and ode < 1e-8, "radial integration")
    print(f"Radial solver {ode:.2g} relative")
    for thickness in (0.06, 0.03):
        group = [r for r in rows if float(r["thickness_fraction"]) == thickness]
        require(
            len(group) == 3
            and all(float(r["ccs_change"]) <= float(r["any_passive_core_bound"]) for r in group),
            "passive steel bound",
        )
        error = max(float(r["ccs_change"]) for r in group)
        bound = max(float(r["any_passive_core_bound"]) for r in group)
        print(f"Clad {thickness:.0%}   steel {error:.5g}  passive {bound:.5g}")


def first_order(medium):
    result = []
    heat = []
    for r in read(HERE / "inputs.csv"):
        x = float(r["x"])
        pec = medium["rod", x]
        cu = medium["copper", x]
        z = complex(float(r["R_ohm_per_m"]), float(r["X_ohm_per_m"]))
        flat = (1 + 1j) * float(r["planar_R_ohm_per_m"])
        length = 1e-3 * complex(float(pec["react_mm_re"]), float(pec["react_mm_im"]))
        tip = 1e-9 * complex(float(pec["tip_nm_re"]), float(pec["tip_nm_im"]))
        predicted = z * length + flat * tip
        actual = 1e3 / admittance(cu) - 1e3 / admittance(pec)
        ohms = z.real * 1e-3 * float(pec["rms_mm"]) + flat.real * 1e-9 * float(pec["tip_rms_nm"])
        direct = 2 * (float(cu["metal_uW"]) + float(cu["tip_uW"])) / abs(admittance(cu)) ** 2
        result.append(abs(predicted / actual - 1))
        heat.append(abs(ohms / direct - 1))
        if x == PROBE:
            print(f"Reaction {predicted:.7f} Ω  direct {actual:.7f} Ω  thermal {direct:.6f} Ω")
    print(f"First-order impedance {max(result):.4%}  heat resistance {max(heat):.4%}")
    require(len(result) == 17 and max(result) < 0.01 and max(heat) < 0.01, "current weighting")


def checks(curves, medium, fine, probes):
    def y(name, x):
        return admittance(medium[name, x])

    power = 0.0
    for r in [*medium.values(), *fine.values()]:
        outputs = [float(r[k]) for k in ("metal_uW", "tip_uW", "dielectric_uW", "radiated_uW")]
        accepted = 500 * admittance(r).real
        require(accepted > 0 and min(outputs) >= 0, "negative power")
        residual = 1 - sum(outputs) / accepted
        require(abs(residual - float(r["relative_residual"])) < 1e-12, "stored power terms")
        power = max(power, abs(residual))
    require(power < 1e-4, "power closure")
    baseline = max(
        abs(y("sheet", float(r["x"])) - admittance(r)) for r in read(HERE.parent / "delta/base.csv")
    )
    mesh = max(abs(y(*key) - admittance(r)) for key, r in fine.items())
    probe = max(abs(curves[n](PROBE) - y(n, PROBE)) for n in CASES)
    print(
        f"Relative flux discrepancy {power:.4g}  PEC {baseline:.4g}  "
        f"refinement {mesh:.4g}  interpolation {probe:.4g} mS"
    )
    require(max(baseline, mesh, probe) < 0.05, "absolute response")
    for name in ("copper", "both"):
        change = []
        for x in (0.4, PROBE, 0.44, 0.46):
            a = y(name, x) - y("rod", x)
            b = admittance(fine[name, x]) - admittance(fine["rod", x])
            change.append(abs(a - b))
        print(f"Refinement in {name} change {max(change):.4g} mS")
        require(max(change) < 0.01, "metal refinement")
    difference = max(
        abs(y("copper", x) - y("rod", x) - y("sheet_cu", x) + y("sheet", x))
        for x in (0.4, PROBE, 0.44, 0.46)
    )
    print(f"Change due to copper on rod vs sheet {difference:.5g} mS")
    for name in ("ccs", "thin", "tip_stress"):
        changes = [abs(admittance(r) - y("copper", x)) for (n, x), r in probes.items() if n == name]
        print(f"{name} vs copper {max(changes):.4g} mS")
    for name in ("rod", "copper", "double", "loss", "debye", "both", "low", "high"):
        diff = max(abs(y(name, x) - y("rod", x)) for x in curves[name].x)
        print(f"{name} max change {diff:.5f} mS")
    for x in (0.39385, 0.42923, 0.44825):
        print(f"x={x:g}  sheet {curves['sheet'](x):.4f}  both {curves['both'](x):.4f} mS")


def roots(curves, fine):
    data = collection("crossings")
    require(len(data) == 12, "missing additional probes")
    roots = {}
    for name, c in curves.items():
        target = c.crossing()
        x = min((p for n, p in data if n == name), key=lambda p: abs(p - target))
        require(abs(x - target) < 1e-12, "missing crossing probe")
        r = admittance(data[name, x])
        roots[name] = -r.imag / c.slope(x).imag * MHZ * 1000
    all_change = max(map(abs, roots.values()))
    change = max(abs(k - roots["rod"]) for name, k in roots.items() if name != "sheet")
    print(
        f"Refined B residual equivalent to {all_change:.4f} kHz absolute, "
        f"{change:.4f} kHz on relative rod shifts"
    )
    require(all_change < 2 and change < 0.1, "near-resonance resolution")
    for x in (0.42923, 0.44825):
        err = abs(admittance(data["both", x]) - curves["both"](x))
        print(f"At marker x={x:g}  direct vs interpolated {err:.5g} mS")
        require(err < 0.05, "marker check")
    diff = admittance(data["wide_drop", PROBE]) - admittance(fine["rod", PROBE])
    implied = -diff.imag / curves["rod"].slope(PROBE).imag * MHZ
    print(f"Δε = −0.006  ΔY {diff:.5f} mS  local equivalent {implied:.4f} MHz")


def records(path, rows, write):
    if write:
        with path.open("w", newline="") as stream:
            out = csv.DictWriter(stream, list(rows[0]), lineterminator="\n")
            out.writeheader()
            out.writerows(rows)
    for old, r in zip(read(path), rows, strict=True):
        for k, value in r.items():
            if isinstance(value, str):
                require(old[k] == value, k)
            else:
                require(abs(float(old[k]) - value) < 1e-8, k)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    materials()
    data = collection("sweep")
    probes = collection("probes")
    fine = collection("refined")
    require((len(data), len(probes), len(fine)) == (144, 22, 16), "missing solve")
    curves = {
        n: Curve({x: admittance(r) for (name, x), r in data.items() if name == n}) for n in CASES
    }
    first_order(data | probes)
    checks(curves, data | probes, fine, probes)
    roots(curves, fine)
    scores, errors = compare(curves)
    records(HERE / "scores.csv", scores, args.write)
    records(HERE / "residuals.csv", errors, args.write)
