"""Replay the prescribed narrow-clearance test from its physical observations."""

import argparse
from math import fsum
from pathlib import Path

from .audit import gap, unique
from .doublet_check import SCALES, power_error
from .tables import HERE, number, read

CENTRE = 0.00444
SIDES = {"nearer": 0.004218, "farther": 0.004662}
VARIATIONS = {
    "wire_axial": {"level": 2},
    "wire_angular": {"angular": 1},
    "wire_quadrature": {"order": 8},
    "support_axial": {"support_axial": 64},
    "support_angular": {"support_angular": 12},
    "support_quadrature": {"branch": 32},
    "mutual_angular": {
        "near_support": 64,
        "near_wire": 12,
        "opposite_support": 40,
        "opposite_wire": 8,
    },
    "mutual_axial": {"polar": 8},
    "mutual_far": {"far_axial": 6, "far_around": 8, "far_radial": 18, "far_decay": 18},
}
FINE = {
    "level": 3,
    "exchange": 0,
    "angular": 2,
    "order": 10,
    "support_axial": 96,
    "support_angular": 16,
    "branch": 40,
    "polar": 10,
    "near_support": 96,
    "near_wire": 16,
    "opposite_support": 48,
    "opposite_wire": 10,
    "far_axial": 8,
    "far_around": 10,
    "far_radial": 20,
    "far_decay": 22,
}


def observables(row):
    """Signed 1 V ring currents and complex fields rescaled to 1 W accepted."""
    data = {k: number(row, k) for k in ("Z", "Iplus", "Iminus", "C", "D", "delta", "slope")}
    data["F"] = tuple(number(row, k) for k in ("Fp", "Fq"))
    data["delta_F"] = tuple(number(row, k) - number(row, k + "0") for k in ("Fp", "Fq"))
    if (
        abs(data["Iplus"] + data["Iminus"] - 2 * data["C"]) > 1e-12
        or abs(data["Iplus"] - data["Iminus"] - 2 * data["D"]) > 1e-12
    ):
        raise ValueError("inconsistent signed ring currents")
    z0 = number(row, "Z0")
    delta = data["Z"] - z0
    if not z0 or not delta or abs(delta - data["delta"]) > 1e-8:
        raise ValueError("inconsistent impedance difference")
    expected = (delta.conjugate() * data["slope"]).real / (abs(z0) * abs(delta))
    if abs(abs(delta / z0) - float(row["R"])) > 1e-12 or abs(expected - float(row["dR"])) > 1e-9:
        raise ValueError("inconsistent response ratio or derivative")
    if not 0 <= float(row["reaction_error"]) < 1e-6 or not 0 <= float(row["residual"]) < 1e-8:
        raise ValueError("failed reaction or residual check")
    return data


def narrow_report(directory=HERE):
    raw = read(Path(directory) / "narrow.csv")
    names = ("fine", *SIDES, *VARIATIONS)
    records = unique(raw, ("grid",), {(k,) for k in names})
    data = {}
    for k in names:
        row = records[k,]
        settings = FINE | VARIATIONS.get(k, {})
        if float(row["gap_m"]) != SIDES.get(k, CENTRE) or any(
            int(row[x]) != v for x, v in settings.items()
        ):
            raise ValueError(f"incorrect fixture or resolution for {k}")
        data[k] = observables(row)
    power = max(map(power_error, raw))
    comparisons = []
    for q, ref in data["fine"].items():
        limit, floor = SCALES[q]
        changes = {k: gap(data[k][q], ref, floor) for k in VARIATIONS}
        worst = max(changes, key=changes.get)
        ok = power < 0.1 and changes[worst] < limit / 2
        comparisons.append(
            dict(
                quantity=q,
                status="resolved" if ok else "unresolved",
                worst=worst,
                maximum_pct=changes[worst],
                balance_pct=power,
                **{k + "_pct": v for k, v in changes.items()},
            )
        )

    r = {k: float(records[k,]["R"]) for k in names}
    derivative = {k: float(records[k,]["dR"]) for k in names}
    central = r["fine"]
    slope = derivative["fine"]
    changes = {k: abs(r[k] - central) / abs(slope) if slope else float("inf") for k in VARIATIONS}
    uncertainty = fsum(changes.values())
    ds = fsum(abs(derivative[k] - slope) for k in VARIATIONS)
    inward = r["nearer"] > central > r["farther"] and max(derivative.values()) < 0
    significant = inward and abs(slope) > ds
    status = "unresolved"
    if (
        significant
        and uncertainty < 0.05 * CENTRE
        and all(x["status"] == "resolved" for x in comparisons)
    ):
        status = "pass" if 0.045 <= central <= 0.055 else "fail"
    return comparisons, dict(
        status=status,
        gap_m=CENTRE,
        R=central,
        dR=slope,
        uncertainty_m=uncertainty,
        slope_spread=ds,
        consistent=significant,
        inward=inward,
        nearer=r["nearer"],
        farther=r["farther"],
        variations_mm={k: 1000 * v for k, v in changes.items()},
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--directory", type=Path, default=HERE)
    args = parser.parse_args()
    rows, decision = narrow_report(args.directory)
    for row in rows:
        print(row["quantity"], row["status"], f"{row['maximum_pct']:.6g}%", row["worst"])
    print(decision)


if __name__ == "__main__":
    main()
