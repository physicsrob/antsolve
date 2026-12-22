"""Check the archived solves and join the individual readings without a solver."""

import argparse
import csv
from math import isclose, isfinite
from pathlib import Path
from statistics import mean

from .model import C, LOADS, SOLVER_C
from .run import GEOMETRY, calculations, jobs
from .samples import HERE, allowances, dots, observed_zero, probe


def key(row):
    return row["load"], row["variant"], row["x"]


def read(path):
    """Index by physical case and frequency, irrespective of batch order."""
    values = {}
    with path.open() as source:
        for raw in csv.DictReader(source):
            row = dict(raw)
            for field, item in raw.items():
                if field not in ("load", "variant", "role"):
                    row[field] = float(item)
                    if not isfinite(row[field]):
                        raise ValueError(f"nonfinite {field} in {raw}")
            if key(row) in values:
                raise ValueError(f"duplicate solve {key(row)}")
            values[key(row)] = row
    return values


def verify(values, *, checkpoint=False):
    """Rebuild the requested frequencies and the steps to each falling zero."""
    pending = values.copy()

    def lookup(load, variant, role, x):
        row = pending.pop((load, variant, x))
        # crossing() assigns the zero label only after checking the residual.
        return {**row, "role": role}

    if not values:
        raise ValueError("empty data file")
    for load, task, variants in jobs():
        for variant in variants:
            before = len(pending)
            try:
                for row in calculations(load, variant, task, compute=lookup):
                    if row["role"] != values[key(row)]["role"]:
                        raise ValueError(
                            f"unexpected marker or crossing role at {key(row)}"
                        )
            except KeyError as exc:
                if not checkpoint or len(pending) != before:
                    raise ValueError(f"missing solve {exc}") from exc
                print("Pending", load, task, variant)
    if pending:
        raise ValueError(f"unexpected solves {tuple(pending)}")

    for row in values.values():
        load, variant, x = key(row)
        for speed, name in ((C, "MHz"), (SOLVER_C, "solver_MHz")):
            if not isclose(
                row[name], speed * x / (1e6 * LOADS[load].perimeter), rel_tol=1e-12
            ):
                raise ValueError(f"frequency conversion at {key(row)}")
        p = row["accepted_mW"]
        if not (p > 0 and isclose(p, row["G_mS"] / 2, rel_tol=1e-12)):
            raise ValueError(f"passive one-volt drive at {key(row)}")
        if row["seam_mA"] <= 0 or not 0 <= row["residual"] < 1e-8:
            raise ValueError(f"closure current or residual at {key(row)}")
        if abs(row["radiated_mW"] - row["radiated8_mW"]) > 1e-6 * p:
            raise ValueError(f"unresolved sphere integral at {key(row)}")
        if abs(p - row["radiated_mW"] - row["heat_mW"]) > 1e-3 * p:
            raise ValueError(f"unbalanced power at {key(row)}")
        if variant == "copper":
            if not (0 < row["heat_mW"] < p):
                raise ValueError(f"nonpassive copper check at {key(row)}")
        elif abs(row["heat_mW"]) > 1e-3 * p:
            raise ValueError(f"spurious dissipation at {key(row)}")


def admittance(row):
    return complex(row["G_mS"], row["B_mS"])


def compare(values):
    """Only the measured component contributes at each physical frequency."""
    print("Stearns (2024), Figs. 6–7. Tulyathan (1976), Figs. 3-2 to 3-4.")
    print(
        "Load    Plot   x          MHz       Read mS   Model mS    Error mS     dx    dy mS"
    )
    differences = {"jacket": [], "block": [], "flank": []}
    controls = {"jacket": [], "block": []}
    for load in LOADS:
        for plot, x, measured in dots(load):
            row = values.get((load, "main", x))
            if row is None:
                print(f"{load:7s} {plot:5s} {x:.7f} read {measured:.3f} mS, pending")
                continue
            component = "G" if plot == "flank" else plot
            prediction = row[component + "_mS"]
            dx, dy = allowances(load, plot)
            error = prediction - measured
            group = "jacket" if load == "jacket" else "block"
            if plot == "flank":
                group = "flank"
            else:
                control = "bare" if load == "jacket" else "empty"
                if (control, "main", x) in values:
                    omitted = values[control, "main", x][component + "_mS"]
                    controls[group].append(abs(omitted - measured))
            differences[group].append(abs(error))
            print(
                f"{load:7s} {plot:5s} {x:.7f} {row['MHz']:9.3f} "
                f"{measured:9.3f} {prediction:10.3f} {error:+11.3f} {dx:.5f} {dy:.3f}"
            )
    for group, errors in differences.items():
        if len(errors) != {"jacket": 5, "block": 8, "flank": 4}[group]:
            continue
        label = f"{group} MAE over {len(errors)} readings = {mean(errors):.4f} mS"
        if len(controls.get(group, ())) == len(errors):
            label += f", metal only {mean(controls[group]):.4f} mS"
        print(label)


def shifts(values):
    roots = {
        (load, variant): x
        for (load, variant, x), row in values.items()
        if row["role"] == "zero"
    }
    print(
        "Load    Variant Observed x   Model x   Model MHz   B (mS)   Residual dx    Signed shift %"
    )
    for load in LOADS:
        observed = "      —" if load == "bare" else f"{observed_zero(load):.6f}"
        variants = ("main", *GEOMETRY) if load == "jacket" else ("main", "fine")
        for variant in variants:
            if (load, variant) not in roots:
                continue
            x = roots[load, variant]
            row = values[load, variant, x]
            # Check with a B slope at the nearest trial, in addition to
            # the X slope on the final bracket used by the search.
            nearby = min(
                (
                    r
                    for (name, mesh, _), r in values.items()
                    if name == load
                    and mesh == variant
                    and r["role"] in ("trial", "bracket")
                ),
                key=lambda r: abs(r["x"] - x),
            )
            slope = (row["B_mS"] - nearby["B_mS"]) / (x - nearby["x"])
            if not slope < 0:
                raise ValueError(f"unexpected local B slope at {key(row)}")
            dx = -row["B_mS"] / slope
            result = (
                f"{load:7s} {variant:6s} {observed:>10s} {x:10.6f} {row['MHz']:11.3f}"
                f" {row['B_mS']:+.6f} {dx:+.3g}"
            )
            reference = "bare" if load == "jacket" else "empty"
            if variant in GEOMETRY:
                if (load, "main") in roots:
                    result += f"   Δx vs nominal {x - roots[load, 'main']:+.6f}"
            elif load not in ("bare", "empty") and (reference, "main") in roots:
                shift = 100 * (x / roots[reference, "main"] - 1)
                result += f" {shift:+10.4f}"
                if reference == "empty":
                    observed_shift = 100 * (
                        observed_zero(load) / observed_zero("empty") - 1
                    )
                    result += f"  observed {observed_shift:+.4f}"
            print(result)
    if ("empty", "main") in roots:
        base = observed_zero("empty")
        delta, _ = allowances("empty", "B")
        for load in ("ptfe", "high"):
            point = observed_zero(load)
            dx, _ = allowances(load, "B")
            lower = 100 * ((point - dx) / (base + delta) - 1)
            upper = 100 * ((point + dx) / (base - delta) - 1)
            print(f"{load} reading sensitivity {lower:+.2f}% to {upper:+.2f}%")


def sparse_jacket(values):
    """Estimate a zero from the same abscissas as the four blue B dots."""
    xs = [x for plot, x, _ in dots("jacket") if plot == "B"]
    if not all(("jacket", "main", x) in values for x in xs):
        return
    for left, right in zip(xs, xs[1:]):
        a, b = (admittance(values["jacket", "main", x]) for x in (left, right))
        if a.imag > 0 > b.imag:
            for name, p, q in (("B", a, b), ("X", 1 / a, 1 / b)):
                x = left + (right - left) * p.imag / (p.imag - q.imag)
                print(f"Jacket from adjacent samples of {name}, x = {x:.6f}")
            return


def diagnostics(values):
    sparse_jacket(values)
    print("Change at fixed x, mS")
    print("Load    Variant   x            ΔG         ΔB         |ΔY|")
    for (load, variant, x), row in values.items():
        if row["role"] == "probe" and (load, "main", x) in values:
            delta = admittance(row) - admittance(values[load, "main", probe(load)])
            line = (
                f"{load:7s} {variant:8s} {x:.7f} "
                f"{delta.real:+10.5f} {delta.imag:+10.5f} {abs(delta):10.5f}"
            )
            if variant == "copper":
                line += f"  heat/accepted {row['heat_mW'] / row['accepted_mW']:.4%}"
            print(line)
    for plot, x, measured in dots("jacket"):
        dx, dy = allowances("jacket", plot)
        keys = [("jacket", "main", q) for q in (x - dx, x, x + dx)]
        if not all(k in values for k in keys):
            continue
        y = [values[k][plot + "_mS"] for k in keys]
        print(
            f"{plot} {x:.5f} read {measured:.3f} ± {dy:.3f}, "
            f"samples {min(y):.3f} to {max(y):.3f} mS"
        )
    high = [
        1000 / admittance(row)
        for (load, variant, x), row in values.items()
        if load == "high" and variant == "main" and 0.977 <= x <= 1.0022
    ]
    r = [z.real for z in high]
    if r:
        print(f"HiK, {len(r)} resistance samples {min(r):.3f} to {max(r):.3f} ohms")
    print(f"{len(values)} direct solves")
    print(f"Maximum linear residual {max(v['residual'] for v in values.values()):.3g}")
    sphere = max(
        abs(v["radiated8_mW"] - v["radiated_mW"]) / v["accepted_mW"]
        for v in values.values()
    )
    print(f"Maximum sphere integral change = {sphere:.3g} of accepted")
    balance = max(
        abs(v["accepted_mW"] - v["radiated_mW"] - v["heat_mW"]) / v["accepted_mW"]
        for v in values.values()
    )
    print(f"Maximum power imbalance = {balance:.3g} of accepted")
    lossless = [v for v in values.values() if v["variant"] != "copper"]
    if not lossless:
        return
    for term in ("heat_mW", "radiated8_mW", "radiated_mW"):
        target = 0 if term == "heat_mW" else 1
        discrepancy = max(abs(v[term] / v["accepted_mW"] - target) for v in lossless)
        print(
            f"Maximum lossless discrepancy for {term} = {discrepancy:.3g} of accepted"
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", nargs="?", type=Path, default=HERE / "solves.csv")
    parser.add_argument(
        "--checkpoint", action="store_true", help="list whole batches still to run"
    )
    args = parser.parse_args()
    data = read(args.path)
    verify(data, checkpoint=args.checkpoint)
    compare(data)
    shifts(data)
    diagnostics(data)
