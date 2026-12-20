"""Reconstruct feeder observables and the support decision from stored data only."""

from math import fsum, isclose, isfinite, pi, sqrt
from pathlib import Path

from .metrics import difference_pct
from .wirecheck import doublet_check as reference
from .wirecheck.audit import unique
from .wirecheck.tables import ETA, HERE as WIRE, number, read

HERE = Path(__file__).resolve().parent / "predictions"
MESH = ("level", "wire_m", "panels", "support_m", "order", "mutual")
GRIDS = {
    "fine": (2, 2, 40, 2, 10, 7),
    "wire_axial": (1, 2, 40, 2, 10, 7),
    "wire_finer": (3, 2, 40, 2, 10, 7),
    "wire_angular": (2, 1, 40, 2, 10, 7),
    "support_axial": (2, 2, 28, 2, 10, 7),
    "support_angular": (2, 2, 40, 1, 10, 7),
    "support_modes": (2, 2, 40, 3, 10, 7),
    "quadrature": (2, 2, 40, 2, 8, 6),
}
HEAT = {"wire_w": (1, 1e-9), "support_w": (1, 1e-9)}


def ensure(test, reason):
    if not test:
        raise ValueError(reason)


def rows(metal, label, directory=HERE):
    return read(directory / f"site-{metal}-{label}.csv")


def survey(metal, directory=HERE):
    samples = rows(metal, "survey", directory)
    ensure(len(samples) == 25, "incomplete sweep")
    bare = number(samples[0], "Z0")
    for i, row in enumerate(samples):
        gap = 2 * (0.05 / 2) ** (i / 24)
        ensure(abs(float(row["gap_m"]) - gap) < 1e-12, "gap or approach order")
        ensure(number(row, "Z0") == bare, "changing bare antenna")
        ensure(0 <= float(row["residual"]) < 1e-8, "sweep residual")
        r = abs(number(row, "delta") / bare)
        ensure(abs(float(row["R"]) - r) < 1e-12, "fractional impedance change")
        ensure(r < 0.05, "5% reached, revisit the clearance decision")
        if i % 4 == 0:
            ensure(isfinite(float(row["dR"])), "nonfinite survey derivative")
    return max(float(x["R"]) for x in samples)


def patterns(metal, directory=HERE):
    return pattern_metrics(rows(metal, "fine-cuts", directory))


def pattern_metrics(records):
    expected = {(plane, str(deg)) for plane in ("xy", "xz", "yz") for deg in range(0, 360, 3)}
    cuts = unique(records, ("plane", "angle_deg"), expected)
    peak, change, field = 0, 0, 0
    for r in cuts.values():
        a, b = (float(r[key]) for key in ("bare_gain", "loaded_gain"))
        f = float(r["field_change_v"])
        ensure(all(isfinite(v) and v >= 0 for v in (a, b, f)), "invalid pattern")
        # Reverse and ordinary triangle inequalities for F at 1 W accepted.
        norm = f * sqrt(2 * pi / ETA)
        ensure(
            abs(sqrt(a) - sqrt(b)) - 1e-12 <= norm <= sqrt(a) + sqrt(b) + 1e-12,
            "inconsistent gain units or field change",
        )
        peak, change, field = max(peak, a), max(change, abs(b - a)), max(field, f)
    return peak, change, field


def traces(directory=HERE):
    labels = (
        "wire_axial-trace",
        "wire_angular-trace",
        "fine-trace",
        "fine-exterior",
        "wire_finer-trace",
    )
    expected = {
        (side, str(z)) for side in ("plus", "minus", "mast") for z in (2.125, 8.125, 13.875)
    }
    data = {k: unique(rows("pec", k, directory), ("location", "z_m"), expected) for k in labels}
    for point, old in data["fine-trace"].items():
        new = data["fine-exterior"][point]
        for key, value in old.items():
            if key.endswith("_Vm"):
                ensure(
                    isclose(float(new[key]), float(value), abs_tol=1e-9),
                    "trace recheck changed the original samples",
                )
    for label in labels[-2:]:
        for r in data[label].values():
            for axis in ("axial", "hoop"):
                ensure(
                    0 <= float(r[axis + "_quad_change_Vm"]) < float(r[axis + "_change_Vm"]),
                    "unresolved approach to metal",
                )
    return data


def values(r):
    v = {key: number(r, key) for key in ("Z", "Iplus", "Iminus", "C", "D")}
    v["F"] = number(r, "Fp"), number(r, "Fq")
    ensure(abs(v["Iplus"] - v["C"] - v["D"]) < 1e-12, "positive ring current")
    ensure(abs(v["Iminus"] - v["C"] + v["D"]) < 1e-12, "negative ring current")
    if "gap_m" in r:
        z0 = number(r, "Z0")
        v["delta"], v["slope"] = number(r, "delta"), number(r, "slope")
        v["delta_F"] = tuple(number(r, p) - number(r, p + "0") for p in ("Fp", "Fq"))
        ensure(abs(v["Z"] - z0 - v["delta"]) < 1e-8, "impedance subtraction")
        ensure(abs(float(r["R"]) - abs(v["delta"] / z0)) < 1e-12, "relative detuning")
        slope = (v["delta"].conjugate() * v["slope"]).real / (abs(v["delta"]) * abs(z0))
        ensure(abs(float(r["dR"]) - slope) < 1e-9, "signed clearance derivative")
        ensure(0 <= float(r["reaction_error"]) < 1e-6, "independent reaction")
    if r.get("metal") == "copper":
        v.update({k: float(r[k]) for k in HEAT})
    return v


def validate(row, grid, metal, *, grids=GRIDS):
    ensure(row["metal"] == metal and row["grid"] == grid, "wrong fixture")
    ensure(tuple(int(row[k]) for k in MESH) == grids[grid], "wrong mesh")
    ensure(
        all(isfinite(float(v)) for k, v in row.items() if k not in ("metal", "grid")), "nonfinite"
    )
    ensure(0 <= float(row["residual"]) < 1e-8, "solve residual")
    v = values(row)
    a, b, w, s = (float(row[k]) for k in ("accepted_w", "radiated_w", "wire_w", "support_w"))
    ensure(a > 0 and b > 0 and abs(a / (0.5 / v["Z"]).real - 1) < 1e-9, "input work")
    if metal == "copper":
        ensure(w > 0 and (s > 0 if "gap_m" in row else s == 0), "missing copper heat")
    else:
        ensure(w == s == 0, "heat on perfect metal")
    error = (b + w + s) / a - 1
    ensure(abs(error) < 0.001 and abs(error - float(row["imbalance"])) < 1e-10, "power balance")


def records(metal, directory=HERE):
    bare = {0: {}}
    if metal == "pec":
        bare.update({1: {}, -1: {}})
    loaded = {}
    for grid in GRIDS:
        entries = rows(metal, grid, directory)
        ensure(
            [float(x["gap_m"]) for x in entries] == ([0.05, 0.0525] if grid == "fine" else [0.05]),
            "endpoints",
        )
        for r in entries:
            validate(r, grid, metal)
        loaded[grid] = entries[0]
        if grid == "fine":
            farther = entries[1]
        if not grid.startswith("support_"):
            unsupported = rows(metal, grid + "-bare", directory)
            ensure(
                [int(x["exchange"]) for x in unsupported]
                == ([0] if grid == "wire_finer" else list(bare)),
                "arm order",
            )
            for r in unsupported:
                validate(r, grid, metal)
                bare[int(r["exchange"])][grid] = r
            ensure(abs(number(bare[0][grid], "C")) < 1e-10, "symmetric common current")
            if len(unsupported) == 3:
                for key, sign in (("C", -1), ("D", 1), ("Z", 1)):
                    ensure(
                        abs(number(unsupported[1], key) - sign * number(unsupported[2], key))
                        < (1e-5 if key == "Z" else 1e-10),
                        "arm reversal",
                    )
        baseline = bare[0].get(grid, bare[0]["fine"])
        for r in entries:
            for key in ("Z", "Fp", "Fq"):
                ensure(abs(number(r, key + "0") - number(baseline, key)) < 1e-9, "changed baseline")
    return bare, loaded, farther


def review(group, target=None):
    """Retain level 1→2. Use level 2→3 for the last step when present."""
    data = {g: values(r) for g, r in group.items()}
    fine = data["fine"]
    scale = fine if target is None else values(target)
    for key, x in fine.items():
        limit, floor = (reference.SCALES | HEAT)[key]
        errors = {
            g: difference_pct(d[key], x, scale[key], floor) for g, d in data.items() if g != "fine"
        }
        initial = {}
        for earlier, later in (("wire_axial", "wire_finer"), ("support_angular", "support_modes")):
            if later in errors:
                initial[earlier] = errors.pop(earlier)
        worst = max(errors, key=errors.get)
        difference = (
            difference_pct(x, scale[key], scale[key], floor) if target is not None else None
        )
        yield dict(
            key=key,
            initial=initial,
            mesh=errors[worst],
            grid=worst,
            reference=difference,
            limit=limit,
            passed=errors[worst] < limit / 2 and (difference is None or difference < limit),
        )


def endpoint(group, farther):
    r = float(group["fine"]["R"])
    slope = float(group["fine"]["dR"])
    ensure(0 < float(farther["R"]) < r < 0.05, "check the measured direction of change")
    last = [row for g, row in group.items() if g not in ("fine", "wire_axial", "support_angular")]
    ensure(all(float(row["dR"]) < 0 for row in [*last, farther]), "local slope changed sign")
    spread = fsum(abs(float(row["dR"]) - slope) for row in last)
    ensure(slope < -spread, "slope unresolved")
    equivalent = fsum(abs(float(row["R"]) - r) for row in last) / abs(slope)
    return r, slope, equivalent


def run(metal):
    bare, loaded, farther = records(metal)
    print(
        f"{metal} largest sample {100 * survey(metal):.6f}%, peak gain and changes", patterns(metal)
    )
    print("50 mm R, dR/dh, equivalent variation in m", endpoint(loaded, farther))
    targets = {}
    if metal == "pec":
        targets.update(
            {int(x["exchange"]): x for x in read(WIRE / "doublet.csv") if x["grid"] == "fine"}
        )
        ensure(all(x["status"] == "resolved" for x in reference.bare_report()), "bare reference")
        for filename in ("support-first.csv", "support.csv"):
            spreads, decision = reference.support_report(name=filename)
            print(
                filename,
                decision["status"],
                [s["quantity"] for s in spreads if s["status"] != "resolved"],
            )
        ensure(decision["status"] == "endpoint", "support reference")
        independent = {r["grid"]: r for r in read(WIRE / "support.csv")}
        targets["loaded"] = independent["fine"]
        interior = independent["farther"]
        ensure(abs(float(farther["gap_m"]) - float(interior["gap_m"])) < 1e-12, "interior point")
        for key in ("delta", "slope", "delta_F"):
            x, y = values(farther)[key], values(interior)[key]
            limit, floor = reference.SCALES[key]
            ensure(difference_pct(x, y, y, floor) < limit, "nearby comparison")
        traces()
    failures = []
    for name, group in (bare | {"loaded": loaded}).items():
        for r in review(group, targets.get(name)):
            if name == "loaded":
                detail = "" if r["reference"] is None else f" independent {r['reference']:.5g}%"
                print(metal, r["key"], r["grid"], f"{r['mesh']:.5g}%{detail}")
            if not r["passed"]:
                failures.append((name, r))
    if failures:
        raise AssertionError(failures)


if __name__ == "__main__":
    for medium in ("pec", "copper"):
        run(medium)
