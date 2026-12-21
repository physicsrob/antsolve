"""Compare independently committed surface and volume bend solutions."""

import csv
from .study import HERE, RADII, TABLE, verify


def rows(path):
    with path.open(newline="") as stream:
        return [{k: float(v) for k, v in r.items()} for r in csv.DictReader(stream)]


def main():
    results = rows(TABLE)
    verify(results)
    final = {(r["mode"], r["radius"]): r for r in results if r["size"] == 24 and r["order"] == 144}
    targets = {(m, r) for m in (0, 1) for r in RADII}
    if set(final) != targets:
        raise ValueError("missing refined predictions")
    columns = dict(
        air="g_air", air_first="h_air", coated="g_loaded", coated_first="h_loaded", loading="drop"
    )
    relaxed = {
        k: k
        for k in ("air_relaxed", "coated_relaxed", "loading_relaxed", "air_charge", "coated_charge")
    }
    for part, pairs in (("reference", columns), ("relaxed", relaxed)):
        errors = []
        other = rows(HERE.parent / "bend" / (part + ".csv"))
        if len(other) != 8 or {(r["m"], r["R"]) for r in other} != targets:
            raise ValueError(f"incomplete volume reference for {part}")
        for r in other:
            s = final[r["m"], r["R"]]
            errors.extend(abs(s[key] - r[field]) for key, field in pairs.items())
        print(
            f"{part}, {len(errors)} comparisons with the meridian solution, max {max(errors):.5g}"
        )
        if not all(x < 1e-8 for x in errors):
            raise ArithmeticError("cross-method disagreement")


if __name__ == "__main__":
    main()
