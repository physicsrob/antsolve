"""Replay the two independent solutions, mesh controls and stored charge checks."""

import csv
import math
from pathlib import Path

HERE = Path(__file__).parent
CENTRE = 0.422578


def rows(name):
    with (HERE / f"{name}.csv").open() as f:
        for row in csv.DictReader(f):
            values = {k: v if k == "case" else float(v) for k, v in row.items()}
            if any(not math.isfinite(v) for k, v in values.items() if k != "case"):
                raise ValueError(f"Invalid data in {name}")
            yield values


def admittance(row, prefix=""):
    return complex(row[prefix + "G_mS"], row[prefix + "B_mS"])


def require(value, label):
    if not value:
        raise ValueError(label)


def edge_power(band, label):
    # If |Q| = A d^p + B d + ..., subtracting |Q|/d at two depths
    # eliminates the regular term. The ratio of two differences removes A.
    depths = [p["depth_um"] for p in band]
    mean_charge = [p[label] / d for p, d in zip(band, depths, strict=True)]
    a, b, c = (depths[i] for i in (0, len(band) // 2, -1))
    u, v, w = (mean_charge[i] for i in (0, len(band) // 2, -1))
    ratio = (u - v) / (v - w)
    lo, hi = 0.2, 0.9
    for _ in range(40):
        p = (lo + hi) / 2
        left, middle, right = (d ** (p - 1) for d in (a, b, c))
        if (left - middle) / (middle - right) > ratio:
            lo = p
        else:
            hi = p
    return (lo + hi) / 2


def wedge_check():
    # Local static solutions vanish on both sides of a thin metal screen.
    # Continuity of potential and normal D sets the exponent independently.
    data = list(rows("edge"))
    for label, eps in [("coated_pC", 2.3), ("bare_pC", 1.0)]:
        predicted = 2 / math.pi * math.atan(math.sqrt((3 * eps + 1) / (eps + 3)))
        print(label, "predicted", f"{predicted:.6f}")
        for first in (0.02, 0.002):
            slopes = []
            adjusted = []
            for low in (0.1, 1.0, 10.0, 100.0):
                # Secants between the first and last vertices of each decade.
                band = [
                    p for p in data if p["first_um"] == first and low <= p["depth_um"] < 10 * low
                ]
                require(len(band) >= 3, "Too few edge samples")
                adjusted.append(edge_power(band, label))
                a, b = band[0], band[-1]
                slopes.append(
                    math.log(b[label] / a[label]) / math.log(b["depth_um"] / a["depth_um"])
                )
            print(f"  First panel {first:g} µm", *(f"{s:.6f}" for s in slopes))
            print("  Regular term removed", *(f"{s:.6f}" for s in adjusted))
            if first == 0.002:
                require(abs(adjusted[0] - predicted) < 0.001, "Recheck corrected edge exponent")
                require(abs(slopes[0] - predicted) < 0.01, "Recheck local edge exponent")


def markers(fine):
    extra = {p["x"]: p for p in rows("markers")}
    reference = {p["x"]: p for p in rows("public_markers")}
    require(set(extra) == set(reference) == {0.39385, 0.40161, 0.42923}, "Unexpected marker grid")
    for x, p in extra.items():
        require(reference[x]["case"] == "sheet" and reference[x]["level"] == 2, "Wrong marker case")
        difference = abs(admittance(p) - admittance(reference[x]))
        print(f"{x:.6f} {admittance(p):.6f} mS, public difference {difference:.8f} mS")
        require(difference < 0.001, "Recheck marker agreement")
    combined = fine | extra
    with (HERE.parent / "fixture" / "jiao.csv").open() as f:
        observed = [r for r in csv.DictReader(f) if float(r["length_over_lambda"]) in combined]
    require(len(observed) == 6, "Recheck measured markers")
    for obs in observed:
        x, component = float(obs["length_over_lambda"]), obs["component"]
        error = combined[x][component + "_mS"] - float(obs["read_mS"])
        print(f"{x:.5f} difference from Jiao {component} {error:+.5f} mS")
    return combined


def check():
    grids = {
        name: {p["x"]: p for p in rows(name)}
        for name in ("coarse", "order", "rim", "fine", "close")
    }
    fine = grids["fine"]
    require(set(fine) == {0.40, CENTRE, 0.43716, 0.46566, 0.48539}, "Unexpected sweep")
    public = {(p["case"], p["x"]): p for p in rows("public")}
    for case, prefix in (("sheet", ""), ("bare", "air_")):
        changes = []
        errors = []
        for x, p in sorted(fine.items()):
            a = admittance(p, prefix)
            b = admittance(grids["coarse"][x], prefix)
            ref = public[case, x]
            require(ref["level"] == 2, "Wrong public grid")
            error = abs(a - admittance(ref))
            errors.append(error)
            changes.append(abs(a - b))
            print(f"{case:5s} {x:.6f} {a:.6f} mS, public difference {error:.8f} mS")
        print(f"  Max coarse to fine {max(changes):.8f} mS")
        require(max(changes + errors) < 0.001, "Recheck sweep or mesh sensitivity")

    combined = markers(fine)
    grids["markers"] = combined
    for key, limit in (
        ("air_balance", 2e-6),
        ("material_flux", 3e-6),
        ("material_leak", 1e-10),
        ("residual", 1e-9),
    ):
        peak = max(abs(row[key]) for row in combined.values())
        print(f"Fine {key} max {peak:.3g}")
        require(peak < limit, f"Review {key}")
    ghost = max(row["transparent_error_mS"] for grid in grids.values() for row in grid.values())
    print(f"Transparent reduction max {ghost:.3g} mS")
    require(ghost < 1e-8, "Transparent jacket did not reduce to the bare operator")
    for name in ("order", "rim", "fine", "close"):
        base = "fine" if name == "close" else "coarse"
        diff = abs(admittance(grids[name][CENTRE]) - admittance(grids[base][CENTRE]))
        print(f"{base} to {name} at {CENTRE} {diff:.8f} mS")
        require(diff < (0.0001 if name == "close" else 0.001), "Recheck local convergence")

    lo, hi = sorted(grids["close"])
    a, b = (admittance(grids["close"][x]) for x in (lo, hi))
    require(a.imag > 0 > b.imag and hi - lo < 3e-6, "Unbracketed resonance")
    t = a.imag / (a.imag - b.imag)
    x = lo + t * (hi - lo)
    print(
        f"Estimated zero {x:.9f}, {x * 299.8 / 0.2032:.4f} MHz, G {(a + t * (b - a)).real:.6f} mS"
    )
    fine_tip = list(rows("fine_charge"))
    close_tip = list(rows("close_charge"))
    changes = []
    require(len(close_tip) == 10, "Incomplete tip data")
    for first, last in zip(fine_tip, close_tip, strict=True):
        key = last["case"], last["depth_mm"]
        require(key == (first["case"], first["depth_mm"]), "Mismatched tip samples")
        changes.append(abs(first["magnitude_fraction"] - last["magnitude_fraction"]))
        charge = complex(last["real_pC"], last["imag_pC"])
        print(f"{key} {abs(charge):.6f} pC, {100 * last['magnitude_fraction']:.4f}%")
    print(f"Tip fraction max change {max(changes) * 100:.6f} percentage points")
    require(max(changes) < 0.0001, "Recheck charge resolution")
    wedge_check()


if __name__ == "__main__":
    check()
