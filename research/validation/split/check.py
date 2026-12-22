"""Replay direct secant solves, printed markers and independent energy derivatives."""

import csv
from math import isclose, isfinite
from pathlib import Path

from ..roundloops.model import BLOCK, C
from ..roundloops.samples import dots, observed_zero

HERE = Path(__file__).parent


def read(path, names):
    with path.open() as f:
        return [
            {k: v if k in names else float(v) for k, v in row.items()} for row in csv.DictReader(f)
        ]


def require(ok, message):
    if not ok:
        raise ValueError(message)


def y(row):
    return complex(row["G_mS"], row["B_mS"])


def work(row):
    return row["radiated_mW"] / row["accepted_mW"] - 1


def check_point(row):
    x = row["x"]
    require(
        isclose(row["MHz"], C * x / BLOCK.perimeter / 1e6, rel_tol=1e-11),
        "wrong physical frequency",
    )
    require(0 <= row["residual"] < 1e-8 and isfinite(abs(y(row))), "solve residual or admittance")
    require(
        row["accepted_mW"] > 0 and isclose(row["accepted_mW"], y(row).real / 2, rel_tol=1e-11),
        "passivity or drive normalization",
    )
    require(isclose(row["radiated_mW"], row["radiated8_mW"], rel_tol=1e-5), "angular integration")
    require(abs(work(row)) < 0.01, "unresolved lossless power imbalance")


def resonant(rows, variant):
    from ..roundloops.run import crossing

    # Replay every abscissa of the safeguarded secant rule. Avoid turning
    # a small plotted susceptance into a predicted zero without solving.
    source = iter(rows)
    seen = []

    def sample(role, x):
        record = next(source, None)
        require(record is not None and record["variant"] == variant, "absent crossing solve")
        require(isclose(record["x"], x, rel_tol=2e-12), "secant abscissa")
        seen.append(record)
        return {**record, "role": role}

    trials = list(crossing(sample, (1.0, 1.045)))
    require(next(source, None) is None, "unexpected crossing solve")
    require(trials == seen and trials[-1]["role"] == "zero", "incorrect crossing or bracket")
    return trials[-1]["x"]


def resonance_shift(rows, empty):
    """Return observed and predicted decreases from the respective empty loop, in percent."""
    zero = resonant([r for r in rows if r["role"] not in ("G", "B")], "main")
    measured = observed_zero("split")
    require(0 < empty and isfinite(empty), "empty reference")
    return 100 * (1 - measured / observed_zero("empty")), 100 * (1 - zero / empty)


def empty_zero():
    (empty,) = (
        r["x"]
        for r in read(HERE.parent / "roundloops/solves.csv", {"load", "variant", "role"})
        if (r["load"], r["variant"], r["role"]) == ("empty", "main", "zero")
    )
    return empty


def decreases():
    empty = empty_zero()
    return resonance_shift(read(HERE / "solves.csv", {"variant", "role"}), empty)


def check_markers(rows):
    for row in rows:
        check_point(row)
    sample = [r for r in rows if r["role"] in ("G", "B")]
    by_name = {(r["variant"], r["role"]): r for r in sample}
    require(len(sample) == len(by_name), "repeated marker")
    required = {(k, "G") for k in ("coarse", "main", "fine", "reversed")} | {("main", "B")}
    require(set(by_name) == required, "missing control or marker")
    for component, x, observed in dots("split"):
        for (_, role), r in by_name.items():
            if role == component:
                require(isclose(r["x"], x, abs_tol=1e-12, rel_tol=0), "changed plot position")
        r = by_name["main", component]
        print(component, x, "measured and modeled, mS", observed, r[component + "_mS"])
    base = by_name["main", "G"]
    for variant in ("coarse", "main", "fine", "reversed"):
        r = by_name[variant, "G"]
        print(variant, "Y and change (mS)", y(r), y(r) - y(base), "P_rad/P_in-1", work(r))
    # The independent outgoing integral is the decisive test for a
    # lossless block. Absorbed power inferred by subtraction is excluded.
    require(
        abs(work(by_name["fine", "G"])) < abs(work(by_name["coarse", "G"])),
        "power did not improve between coarse and fine grids",
    )
    empty = empty_zero()
    measured, predicted = resonance_shift(rows, empty)
    print("measured x and shift (%)", observed_zero("split"), -measured)
    print("predicted x and shift (%)", empty * (1 - predicted / 100), -predicted)
    print("worst abs(balance) main", max(abs(work(r)) for r in rows if r["variant"] == "main"))


def check_slopes(rows):
    expected = [
        (method, n, side)
        for method, count in (("volume", (5, 7)), ("surface", (1, 2, 3)))
        for n in count
        for side in ("near", "far")
    ]
    keys = [(r["method"], r["resolution"], r["side"]) for r in rows]
    require(keys == expected, "variation grid")
    result = {
        k: (complex(r["dG_S"], r["dB_S"]), r["heat_W"]) for k, r in zip(keys, rows, strict=True)
    }
    for slope, heat in result.values():
        require(isfinite(heat) and heat > 0 and isfinite(abs(slope)), "nonphysical first variation")
    for side in ("near", "far"):
        ref = result["volume", 7, side]
        require(abs(ref[0]) <= 2 * ref[1] * (1 + 1e-12), "reciprocity magnitude bound")

        def error(method, n):
            return tuple(abs(a / b - 1) for a, b in zip(result[method, n, side], ref, strict=True))

        print(side, "volume change", error("volume", 5))
        for n in range(1, 4):
            print(side, n, "relative dY and heating discrepancies", error("surface", n))
        require(max(error("volume", 5)) < 1e-3, "field integral unresolved")
        require(max(error("surface", 3)) < max(error("surface", 1)), "slope has not improved")


def main():
    check_slopes(read(HERE / "variation.csv", {"method", "side"}))
    check_markers(read(HERE / "solves.csv", {"variant", "role"}))


if __name__ == "__main__":
    main()
