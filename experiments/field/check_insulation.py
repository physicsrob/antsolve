"""Replay both solutions of the physical gap with a finite touching jacket."""

from math import isclose
from pathlib import Path

from ..assembly.wirecheck.audit import gap, unique
from ..assembly.wirecheck.tables import number, read
from .jacket import compare

HERE = Path(__file__).resolve().parent / "insulated"
LABELS = ("bare", "coated", "transparent")
LIMITS = {"bare_Z": 1, "coated_Z": 1, "change": 1, "heat": 1, "radiation": 1, "Fz": 1, "slope": 3}


def observations(rows, *, refined=True):
    cases = unique(rows, ("label",), {(name,) for name in LABELS})
    for name in LABELS:
        row = cases[name,]
        accepted, heat, radiated = (float(row[k]) for k in ("accepted_W", "heat_W", "radiated_W"))
        imbalance = (heat + radiated) / accepted - 1
        z = number(row, "Z")
        if not (
            isclose(accepted, (0.5 / z).real, rel_tol=1e-10)
            and isclose(imbalance, float(row["imbalance"]), abs_tol=1e-12)
        ):
            raise ValueError("inconsistent peak voltage or power accounting")
        if not (accepted > 0 and radiated > 0 and (heat > 0 if name == "coated" else heat == 0)):
            raise ValueError("nonpassive dipole")
        if abs(number(row, "slope")) > 2 * heat * abs(z) ** 2 / 0.05 * (1 + 1e-6):
            raise ValueError("permittivity sensitivity exceeds the loss bound")
        if refined and (
            abs(imbalance) >= 1e-3
            or abs(float(row["angle_error_W"])) > 1e-4 * radiated
            or not 0 <= float(row["residual"]) < 1e-5
        ):
            raise ValueError("check balance, angular resolution and equation residual")
    a, b, c = (cases[name,] for name in LABELS)
    bare = number(a, "Z")
    total = number(b, "Z")
    if refined and abs(number(c, "Z") / bare - 1) >= 0.001:
        raise ValueError("a transparent jacket changed the impedance")
    return dict(
        bare_Z=bare,
        coated_Z=total,
        change=total - bare,
        heat=float(b["heat_W"]),
        radiation=float(b["radiated_W"]),
        Fz=number(b, "Fz"),
        slope=number(b, "slope"),
    )


def difference(path, values):
    (row,) = read(path)
    delta = number(row, "derivative")
    relative = abs(delta / values["slope"] - 1)
    if not (
        0 < float(row["step"]) < 0.01
        and isclose(relative, float(row["relative_error"]), rel_tol=1e-6, abs_tol=1e-10)
        and relative < 1e-3
    ):
        raise ValueError("material gradient disagrees with displacement in permittivity")


def open_tube():
    rows = read(HERE / "span.csv")
    tests = {(str(w), str(n)) for w in (0.5 / 21, 0.002) for n in (256, 512, 1024)}
    table = unique(rows, ("span_m", "modes"), tests)
    for width in (0.5 / 21, 0.002):
        z = [number(table[str(width), str(n)], "Z") for n in (256, 512, 1024)]
        if not abs(z[2] - z[1]) < min(0.005, abs(z[1] - z[0])):
            raise ValueError("unresolved open-rim spectral reference")
    if abs(z[2] - (72.37128 + 1.16849j)) >= 1e-5:
        raise ValueError("the open span no longer corresponds to the public control")


def check():
    open_tube()
    first, middle, fine = (
        observations(read(HERE / f"level{i}.csv"), refined=i > 1) for i in (1, 2, 3)
    )
    difference(HERE / "level2_difference.csv", middle)
    for i, current in enumerate((first, middle, fine), 1):
        initial = observations(read(HERE / "initial" / f"level{i}.csv"))
        if i == 2:
            difference(HERE / "initial/level2_difference.csv", initial)
        if any(gap(current[k], initial[k], 0) >= 0.001 for k in LIMITS):
            raise ValueError("direct material weighting altered the initial jacket calculation")
    study = compare.read("fine")
    reference = compare.values(study)
    grids = [compare.read(tag) for tag in compare.ORDER]
    for grid in grids:
        loaded = grid["coated"]
        if not (
            abs(compare.balance(loaded)) < 1e-3
            and abs(compare.flux_balance(loaded)) < 1e-3
            and abs(loaded["flux_W"] / loaded["heat_W"] - 1) < 0.01
            and abs(compare.z(grid["transparent"]) / compare.z(grid["bare"]) - 1) < 1e-3
        ):
            raise ValueError("unresolved independent jacket power or air comparison")
    failures = []
    for key, limit in LIMITS.items():
        error = gap(fine[key], reference[key], 0.0)
        pilot = gap(first[key], fine[key], 0.0)
        change = gap(middle[key], fine[key], 0.0)
        print(
            f"{key:10} {fine[key]:.7g}   comparison {error:.6g}%, "
            f"last refinement {change:.6g}%, pilot {pilot:.6g}%"
        )
        shift = max(gap(compare.values(g)[key], reference[key], 0) for g in grids)
        if error >= limit or max(change, shift) >= limit / 2:
            failures.append(key)
    if failures:
        raise AssertionError(f"unresolved insulation comparisons {failures}")


if __name__ == "__main__":
    check()
