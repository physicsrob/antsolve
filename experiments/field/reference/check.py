"""Standard-library replay of the independent driven-soil records."""

import argparse
from math import sqrt
from pathlib import Path

from experiments.assembly.wirecheck.audit import gap, unique
from experiments.assembly.wirecheck.tables import number, read

HERE = Path(__file__).resolve().parent

COMMON = (
    "fine",
    "wire_axial",
    "wire_angular",
    "wire_quadrature",
    "support_axial",
    "support_angular",
    "support_quadrature",
    "mutual",
    "power_spectrum",
    "power_surface",
)
SOIL = COMMON + ("projection_axial", "projection_angular", "earth_spectrum", "earth_table")
SCALES = {
    "Z": (1, 0.01),
    "delta": (1, 0.01),
    "earth": (1, 0.01),
    "height": (3, 0.1),
    "slope": (3, 0.1),
    "F": (2, 1e-7),
    "delta_F": (2, 1e-7),
    "F1": (2, 1e-5),
    "delta_F1": (2, 1e-5),
    "accepted_w": (1, 1e-9),
    "sky_w": (1, 1e-9),
    "prop_w": (1, 1e-9),
    "evan_w": (1, 1e-9),
}


def observables(row):
    out = {k: number(row, k) for k in ("Z", "height")}
    if int(row["support"]):
        out["slope"] = number(row, "slope")
    for suffix in ("", "1"):
        out["F" + suffix] = tuple(number(row, "F" + pol + suffix) for pol in ("p", "q"))
    for k in ("accepted_w", "sky_w", "prop_w", "evan_w"):
        out[k] = float(row[k])
    return out


def metrics(row):
    value = observables(row)
    work = value["accepted_w"]
    if work <= 0 or abs((1 / value["Z"]).real / (2 * work) - 1) > 1e-10:
        raise ValueError("input work inconsistent with a one-volt drive")
    if any(abs(a - b * sqrt(work)) > 1e-11 for a, b in zip(value["F"], value["F1"], strict=True)):
        raise ValueError("inconsistent field normalization")
    sky, prop, evan = (value[k] for k in ("sky_w", "prop_w", "evan_w"))
    if min(sky, prop, evan) < 0:
        raise ValueError("negative radiated or transmitted power")
    if row["medium"] == "free" and (evan or value["height"]):
        raise ValueError("free-space fixture has a soil contribution")
    if not int(row["support"]) and number(row, "slope"):
        raise ValueError("gap derivative without a support")
    return {
        "balance_pct": 100 * abs((sky + prop + evan) / work - 1),
        "omission_pct": 100 * abs((sky + prop) / work - 1),
        "residual": float(row["residual"]),
        "reaction_error": float(row["reaction_error"]),
    }


def differences(with_support, bare):
    result = {"delta": with_support["Z"] - bare["Z"]}
    for k in ("F", "F1"):
        result["delta_" + k] = tuple(a - b for a, b in zip(with_support[k], bare[k], strict=True))
    return result


def records(directory=HERE, *, lifted=False):
    name = "lifted.csv" if lifted else "nominal.csv"
    rounds = {"soil": SOIL} if lifted else {"free": COMMON, "soil": SOIL}
    expected = {(k, m, str(body)) for m, grids in rounds.items() for body in (0, 1) for k in grids}
    data = unique(read(Path(directory) / name), ("grid", "medium", "support"), expected)
    for (grid, _, loaded), row in data.items():
        wire = (
            2 if grid == "wire_axial" else 3,
            1 if grid == "wire_angular" else 2,
            8 if grid == "wire_quadrature" else 10,
        )
        support = (40 if grid == "support_axial" else 64, 2 if grid == "support_angular" else 3)
        settings = wire + (support if int(loaded) else (0, 0))
        keys = ("level", "angular", "order", "support_axial", "support_angular")
        if tuple(int(row[k]) for k in keys) != settings:
            raise ValueError("unexpected conductor resolution")
        if float(row["lift_m"]) != (1.25 if lifted else 0):
            raise ValueError("incorrect height translation")
    return data


def reference_report(directory=HERE, *, lifted=False):
    data = records(directory, lifted=lifted)
    values = {k: observables(row) for k, row in data.items()}
    quality = {k: metrics(row) for k, row in data.items()}
    results = []
    for medium in ("soil",) if lifted else ("free", "soil"):
        grids = SOIL if medium == "soil" else COMMON
        for loaded in ("0", "1"):
            group = {}
            for grid in grids:
                value = values[grid, medium, loaded].copy()
                if int(loaded):
                    value.update(differences(value, values[grid, medium, "0"]))
                if medium == "soil" and not lifted:
                    control = grid if grid in COMMON else "fine"
                    value["earth"] = value["Z"] - values[control, "free", loaded]["Z"]
                group[grid] = value

            for key, ref in group["fine"].items():
                limit, floor = SCALES[key]
                changes = {g: gap(group[g][key], ref, floor) for g in grids if g != "fine"}
                worst = max(changes, key=changes.get)
                checks = [quality[g, medium, loaded] for g in grids]
                if key.startswith("delta"):
                    checks.extend(quality[g, medium, "0"] for g in grids)
                elif key == "earth":
                    checks.extend(quality[g, "free", loaded] for g in COMMON)
                balance = max(item["balance_pct"] for item in checks)
                converged = all(
                    0 <= x["residual"] < 1e-8 and 0 <= x["reaction_error"] < 1e-6 for x in checks
                )
                ok = changes[worst] < limit / 2 and balance < 0.1 and converged
                results.append(
                    dict(
                        medium=medium,
                        support=int(loaded),
                        quantity=key,
                        status="resolved" if ok else "unresolved",
                        worst=worst,
                        maximum_pct=changes[worst],
                        balance_pct=balance,
                        omission_pct=quality["fine", medium, loaded]["omission_pct"],
                        **{g + "_pct": v for g, v in changes.items()},
                    )
                )
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--directory", type=Path, default=HERE)
    parser.add_argument("--lifted", action="store_true")
    args = parser.parse_args()
    for row in reference_report(args.directory, lifted=args.lifted):
        print(
            row["medium"],
            row["support"],
            row["quantity"],
            row["status"],
            f"max={row['maximum_pct']:.5g}% ({row['worst']})",
            f"imbalance={row['balance_pct']:.4g}% / omit={row['omission_pct']:.4g}%",
        )


if __name__ == "__main__":
    main()
