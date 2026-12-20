"""Compare the stored boundary and volume solutions, using only the standard library."""

import csv
from hashlib import sha256
from math import isfinite
from pathlib import Path

from .metrics import difference_pct
from .volume import check as volume
from .volume.check import number

HERE = Path(__file__).resolve().parent / "predictions"
KEYS = ("level", "sides", "modes", "plate", "cells", "order", "mutual")


def configurations(case, *, refined=False):
    nominal = case == "nominal"
    n = 8 if refined else 6
    base = (2, 12, 0, 20, n, 12, 6) if nominal else (2, 0, 3, 20, n, 12, 6)
    metal = (8, 0, 16) if nominal else (0, 2, 16)
    prefix = "refined_" if refined else ""
    return {
        "solid8" if refined else "fine": base,
        "solid7" if refined else "solid": (*base[:4], n - 1, *base[5:]),
        prefix + "metal": (2, *metal, *base[4:]),
        prefix + "axial": (3, *base[1:]),
        prefix + "quadrature": (*base[:5], 10, 5),
    }


def read(case, label, directory=HERE):
    with (directory / f"{case}-{label}.csv").open(newline="") as f:
        (row,) = csv.DictReader(f)
    flux = label in ("flux24", "flux32")
    if row["case"] != case or row["refinement"] != ("fine" if flux else label):
        raise ValueError("wrong fixture or refinement")
    if flux:
        if label != "flux" + row["flux_order"]:
            raise ValueError("wrong flux file")
    else:
        volume.validate(row)
        settings = configurations(case) | configurations(case, refined=True)
        if tuple(int(row[k]) for k in KEYS) != settings[label]:
            raise ValueError(f"incorrect discretization for {case} {label}")
        if not 0 <= float(row["reciprocity"]) < 1e-7:
            raise ValueError("transmission and reception disagree")
    return row


def check_flux(row, *others):
    """Keep the first coarse flux and require a small last exterior quadrature change."""
    orders = (24, 32) if row["case"] == "reserved" else (24,)
    if tuple(int(more["flux_order"]) for more in others) != orders:
        raise ValueError("incorrect exterior quadrature")
    for more in others:
        for k in ("Z", "P", "Q"):
            expected = number(row, "air_" + k) + number(row, "d" + k)
            if not abs(number(more, "AB_" + k) - expected) < 1e-10:
                raise ValueError("flux control changed the solved state")
    results = {}
    for tag in "AB":
        key = f"heat_{tag}_W"
        heat = float(row[key])
        if not all(abs(heat - float(more[key])) < 1e-14 for more in others):
            raise ValueError("flux control changed heat")
        scale = max(heat, 1e-6)
        values = [float(row[f"flux_{tag}_{q}_W"]) for q in (10, 16)]
        values.extend(float(more[f"flux_{tag}_W"]) for more in others)
        error = [100 * abs(v - heat) / scale for v in values]
        movement = 100 * abs(values[-1] - values[-2]) / scale
        if not (all(map(isfinite, error)) and error[-1] < 1 and movement < 0.5):
            raise ValueError(f"unresolved exterior flux through box {tag}")
        air = abs(number(row, f"air_{tag}_residual"))
        null_heat = float(row[f"air_{tag}_heat_W"])
        if not (air < 0.01 * abs(number(row, "dZ")) and abs(null_heat) < 1e-9):
            raise ValueError(f"large transparent interface residual on {tag}")
        results[tag] = dict(error=error, movement=movement, residual=air, heat=null_heat)
    return results


def reversed_checks(original, swapped):
    """Check the offset model with the two solids in reverse order at eight divisions."""
    if swapped["sequence"] != "BA" or any(
        original[k] != swapped[k] for k in ("case", "refinement", *KEYS)
    ):
        raise ValueError("unexpected body order or mesh")
    errors = {}
    for k in ("Z", "P", "Q"):
        expected = number(original, "air_" + k) + number(original, "d" + k)
        errors[k] = abs(number(swapped, "AB_" + k) / expected - 1)
    for k in ("feed_W", "radiated_W", "heat_A_W", "heat_B_W"):
        errors[k] = abs(number(swapped, k) / number(original, k) - 1)
    if not all(x < 1e-8 for x in errors.values()):
        raise ValueError("exchanging materials changed the solution")
    flux_errors = {}
    for tag in "AB":
        power = number(swapped, f"heat_{tag}_W")
        low, high = (number(swapped, f"flux_{tag}_{q}_W") for q in (24, 32))
        scale = max(1e-6, power)
        last = 100 * abs(high - power) / scale
        change = 100 * abs(low - high) / scale
        if not (last < 1 and change < 0.5):
            raise ValueError(f"unresolved refined flux at {tag}")
        flux_errors[tag] = (last, change)
    return max(errors.values()), flux_errors


def distances(a, b, scale):
    """Use the fine volume denominator for both sets of refinements."""
    va, vb, ref = (volume.metrics(r) for r in (a, b, scale))
    return {k: difference_pct(va[k], vb[k], ref[k], volume.FLOORS[k]) for k in ref}


def movements(rows, scale):
    return {k: distances(value, rows["fine"], scale) for k, value in rows.items() if k != "fine"}


def scores(case, candidate, reference):
    ref = reference["fine"]
    trial = candidate["fine"]
    delta = distances(trial, ref, ref)
    changes = movements(candidate, ref), movements(reference, ref)
    for key, limit in volume.LIMITS.items():
        a, b = (max((e[key], tag) for tag, e in group.items()) for group in changes)
        diagnostic = case == "reserved" and key in volume.NOMINAL_ONLY
        passed = delta[key] < limit and max(a[0], b[0]) < limit / 2
        yield dict(
            key=key,
            limit=limit,
            difference=delta[key],
            surface=a,
            volume=b,
            diagnostic=diagnostic,
            passed=passed,
        )


def direct_effect(rows):
    fine = rows["fine"]
    for name, f in (
        ("direct", volume.direct),
        ("interaction", lambda r: volume.metrics(r)["interaction"][0]),
    ):
        z = f(fine)
        spread = max(abs(f(r) - z) for r in rows.values())
        if not abs(z) > 5 * spread:
            raise ValueError(f"{name} signal too small for mesh uncertainty")
        yield z, spread


def run(case):
    if case == "reserved":
        expected, name = (volume.HERE / "reserved.sha256").read_text().split()
        if (
            name != "reserved.csv"
            or sha256((volume.HERE / name).read_bytes()).hexdigest() != expected
        ):
            raise ValueError("reserved reference differs from its sealed prediction")
    reference = volume.load(case)
    candidate = {tag: read(case, tag) for tag in configurations(case)}
    extra = [read(case, "flux24")]
    if case == "reserved":
        extra.append(read(case, "flux32"))
    controls = check_flux(candidate["fine"], *extra)
    for tag, data in controls.items():
        errors = " → ".join(f"{e:.5g}%" for e in data["error"])
        print(f"{case} {tag} flux {errors}, transparent residual {data['residual']:.5g} Ω")
    if case == "nominal":
        for name, a, b in zip(
            ("direct", "interaction"),
            direct_effect(candidate),
            direct_effect(reference),
            strict=True,
        ):
            print(
                f"{name} {a[0]:.6f} Ω, independent {b[0]:.6f} Ω, spread ≤ {max(a[1], b[1]):.6f} Ω"
            )
    if case == "reserved":
        initial = list(scores(case, candidate, reference))
        missed = [r["key"] for r in initial if not r["passed"] and not r["diagnostic"]]
        print("First six-division comparison unresolved", missed)
        for s in initial:
            if s["key"] in missed:
                print(
                    "first",
                    s["key"],
                    f"{s['difference']:.5f}% vs volume, {s['surface'][0]:.5f}% mesh change",
                )
        if not {"dx_B_Z", "dx_B_F"}.issubset(missed):
            raise ValueError("the first sensitivity miss disappeared")
        final = {tag: read(case, tag) for tag in configurations(case, refined=True)}
        final["fine"] = final.pop("solid8")
        candidate = final
        with (HERE / "reserved-reversed.csv").open(newline="") as f:
            (reversed_row,) = csv.DictReader(f)
        print("Body reversal and refined flux", reversed_checks(candidate["fine"], reversed_row))
    failed = []
    for result in scores(case, candidate, reference):
        a, b = result["surface"], result["volume"]
        print(
            case,
            result["key"],
            f"{result['difference']:.5f}%",
            f"surface {a[1]} {a[0]:.5f}%",
            f"volume {b[1]} {b[0]:.5f}%",
            "(diagnostic)" if result["diagnostic"] else "",
        )
        if not result["passed"] and not result["diagnostic"]:
            failed.append(result["key"])
    if failed:
        raise AssertionError(f"{case} unresolved {failed}")


if __name__ == "__main__":
    for case in volume.CENTERS:
        run(case)
