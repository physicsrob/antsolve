"""Reference spreads and clearance decisions, using only the stored physical observables."""

import argparse
from math import fsum
from pathlib import Path

from .audit import gap, unique
from .tables import HERE, number, read

BARE = ("fine", "wire_axial", "wire_angular", "wire_quadrature")
LOADED = BARE + ("support_axial", "support_angular", "support_quadrature", "mutual")
SCALES = {
    "Z": (1, 0.01),
    "delta": (1, 0.01),
    "slope": (3, 0.1),
    "Iplus": (1, 1e-6),
    "Iminus": (1, 1e-6),
    "C": (1, 1e-6),
    "D": (1, 1e-6),
    "F": (2, 1e-5),
    "delta_F": (2, 1e-5),
}


def observables(row):
    """Z and currents at 1 V peak. The field pair is normalized to 1 W accepted."""
    grid = row["grid"]
    expected = (1 if grid == "wire_angular" else 2, 8 if grid == "wire_quadrature" else 10)
    if (int(row["angular"]), int(row["order"])) != expected:
        raise ValueError("incorrect wire resolution")
    out = {key: number(row, key) for key in ("Z", "Iplus", "Iminus", "C", "D")}
    out["F"] = number(row, "Fp"), number(row, "Fq")
    if (
        abs(out["Iplus"] + out["Iminus"] - 2 * out["C"]) > 1e-12
        or abs(out["Iplus"] - out["Iminus"] - 2 * out["D"]) > 1e-12
    ):
        raise ValueError("inconsistent signed ring currents")
    if "gap_m" in row:
        if int(row["support_axial"]) != (40 if grid == "support_axial" else 64):
            raise ValueError("incorrect support axial resolution")
        out["delta"], out["slope"] = number(row, "delta"), number(row, "slope")
        out["delta_F"] = tuple(number(row, x) - number(row, x + "0") for x in ("Fp", "Fq"))
        z0 = number(row, "Z0")
        delta = out["Z"] - z0
        expected = (delta.conjugate() * out["slope"]).real / (abs(delta) * abs(z0))
        if (
            abs(delta - out["delta"]) > 1e-8
            or abs(abs(delta / z0) - float(row["R"])) > 1e-12
            or abs(expected - float(row["dR"])) > 1e-9
        ):
            raise ValueError("inconsistent support response")
        if abs(float(row["reaction_error"])) > 1e-6:
            raise ValueError("support reaction differs from impedance subtraction")
    if not 0 <= float(row["residual"]) < 1e-8:
        raise ValueError("unconverged current solve")
    return out


def power_error(row):
    """Percent of accepted work."""
    work = 0.5 * (1 / number(row, "Z")).real
    if work <= 0 or abs(float(row["accepted_w"]) / work - 1) > 1e-10:
        raise ValueError("inconsistent feed work")
    return 100 * abs(float(row["radiated_w"]) / work - 1)


def check(rows):
    data = {k: observables(row) for k, row in rows.items()}
    power = max(map(power_error, rows.values()))
    out = []
    for key, ref in data["fine"].items():
        limit, floor = SCALES[key]
        changes = {k: gap(r[key], ref, floor) for k, r in data.items() if k != "fine"}
        peak = max(changes, key=changes.get)
        ok = changes[peak] < limit / 2 and power < 0.1
        out.append(
            dict(
                quantity=key,
                status="resolved" if ok else "unresolved",
                worst=peak,
                maximum_pct=changes[peak],
                balance_pct=power,
                **{k + "_pct": v for k, v in changes.items()},
            )
        )
    return out


def bare_report(directory=HERE):
    values = read(Path(directory) / "doublet.csv")
    rows = unique(values, ("exchange", "grid"), {(s, g) for s in ("0", "1", "-1") for g in BARE})
    if any(int(r["level"]) != 2 - (r["grid"] == "wire_axial") for r in values):
        raise ValueError("incorrect bare wire resolution")
    result = []
    for s in ("0", "1", "-1"):
        result.extend(dict(exchange=int(s), **row) for row in check({g: rows[s, g] for g in BARE}))
    for grid in BARE:
        a, b = rows["1", grid], rows["-1", grid]
        if (
            abs(number(rows["0", grid], "C")) > 1e-10
            or abs(number(a, "C") + number(b, "C")) > 1e-10
            or abs(number(a, "D") - number(b, "D")) > 1e-10
            or abs(number(a, "Z") - number(b, "Z")) > 1e-5
        ):
            raise ValueError("doublet arm reversal failed")
    return result


def support_report(directory=HERE, *, name="support.csv"):
    raw = read(Path(directory) / name)
    values = [float(row["gap_m"]) for row in raw if row["grid"] == "fine"]
    if len(values) != 1 or not 0.05 <= values[0] <= 2:
        raise ValueError("expected one central reference in the clearance range")
    h = values[0]
    expected = {g: h for g in LOADED}
    for side, factor in (("nearer", 0.95), ("farther", 1.05)):
        distance = round(h * factor, 15)
        if 0.05 <= distance <= 2:
            expected[side] = distance
    data = unique(raw, ("grid",), {(g,) for g in expected})
    order = int(data["fine",]["support_angular"])
    if order not in (2, 3):
        raise ValueError("unexpected support order")
    for grid, distance in expected.items():
        row = data[grid,]
        if float(row["gap_m"]) != distance or int(row["exchange"]) != 0:
            raise ValueError("incorrect support fixture")
        if int(row["level"]) != order - (grid == "wire_axial"):
            raise ValueError("incorrect support wire resolution")
        if int(row["support_angular"]) != order - (grid == "support_angular"):
            raise ValueError("incorrect support angular resolution")
        observables(row)
    spreads = check({g: data[g,] for g in LOADED})
    central = data["fine",]
    r = float(central["R"])
    slope = float(central["dR"])
    differences = [abs(float(data[g,]["R"]) - r) for g in LOADED if g != "fine"]
    uncertainty = fsum(differences) / abs(slope) if slope else float("inf")
    slopes = [float(row["dR"]) for row in raw]
    for label in ("nearer", "farther"):
        if label in expected:
            slopes.append((float(data[label,]["R"]) - r) / (expected[label] - h))
    uncertainty_slope = fsum(abs(float(data[g,]["dR"]) - slope) for g in LOADED if g != "fine")
    both = {"nearer", "farther"}.issubset(expected)
    significant = abs(slope) > uncertainty_slope and all(slope * v > 0 for v in slopes)
    status = "unresolved"
    if max(map(power_error, raw)) < 0.1 and all(row["status"] == "resolved" for row in spreads):
        if both and uncertainty < 0.05 * h and significant:
            status = "pass" if 0.045 <= r <= 0.055 else "fail"
        elif h in (0.05, 2.0) and significant:
            status = "endpoint"
    return spreads, dict(
        status=status,
        gap_m=h,
        R=r,
        dR=slope,
        uncertainty_m=uncertainty,
        slope_spread=uncertainty_slope,
        consistent=significant,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--directory", type=Path, default=HERE)
    parser.add_argument("--support", nargs="?", const="support.csv")
    args = parser.parse_args()
    if args.support:
        report, decision = support_report(args.directory, name=args.support)
        print(decision)
    else:
        report = bare_report(args.directory)
    for row in report:
        print(
            row.get("exchange", ""),
            row["quantity"],
            row["status"],
            f"{row['maximum_pct']:.5g}%",
            row["worst"],
        )


if __name__ == "__main__":
    main()
