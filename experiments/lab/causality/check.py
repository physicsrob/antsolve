"""Evaluate saved positive-real examples directly. Only the standard library is needed."""

from argparse import ArgumentParser
import json
from math import pi
from pathlib import Path

from ..delta.curves import MHZ, read
from . import axis

HERE = Path(__file__).resolve().parent


def check(rows, circuit, wide):
    """Each branch is a series RLC with positive conductance and positive Q."""
    q, shunt = circuit["Q"], circuit["C_pF"]
    modes = circuit["modes"]
    assert q > 0 and shunt >= 0 and all(p > 0 and g > 0 for p, g in modes)
    slope_c = 2j * pi * MHZ * 1e-3 * shunt

    def y(x):
        return slope_c * x + sum(g / (1 + 1j * q * (x / p - p / x)) for p, g in modes)

    def slope(x):
        return slope_c - sum(
            g * 1j * q * (1 / p + p / x**2) / (1 + 1j * q * (x / p - p / x)) ** 2 for p, g in modes
        )

    # The sampled minimum and maximum suffice to prove intersection by continuity.
    # A failure of this sufficient test cannot exclude all other passive circuits.
    used, gap = 0.0, 0.0
    for imag, x, v, dx, dy in rows:
        values = [y(x + h).imag if imag else y(x + h).real for h in (-dx, 0, dx)]
        difference = max(min(values) - v, v - max(values))
        used = max(used, difference / dy)
        gap = max(gap, difference - dy)
    assert used <= circuit["fractional_dy"] + 1e-6
    a, b = (0.1, 0.75) if wide else (0.24, 0.59)
    grid = [a + (b - a) * i / 2048 for i in range(2049)]
    slopes = [slope(x) for x in grid]
    turns = tuple(
        sum(getattr(u, c) * getattr(v, c) < 0 for u, v in zip(slopes, slopes[1:]))
        for c in ("real", "imag")
    )

    def zero(f, left, right):
        assert f(left) > 0 > f(right)
        for _ in range(48):
            x = (left + right) / 2
            if f(x) > 0:
                left = x
            else:
                right = x
        return (left + right) / 2

    crossing = zero(lambda x: y(x).imag, 0.38, 0.46)
    xp = zero(lambda x: slope(x).real, 0.38, 0.46)
    half = y(xp).real / 2
    low = zero(lambda x: half - y(x).real, 0.30, xp)
    high = zero(lambda x: y(x).real - half, xp, 0.55)
    print(
        len(rows),
        len(modes),
        f"{used:.6f} {gap:.5f}",
        turns,
        f"{crossing:.5f} {1000 / y(crossing).real:.3f} {(high - low) / xp:.4%}",
    )
    if wide and q == 12:
        roots = []
        for i, (u, v) in enumerate(zip(slopes, slopes[1:])):
            if u.real * v.real < 0:
                sign = 1 if u.real > 0 else -1
                roots.append(zero(lambda x: sign * slope(x).real, grid[i], grid[i + 1]))
        for left, right in zip(roots, roots[1:]):
            if (right < xp - 1e-6 and y(left).real > y(right).real) or (
                left > xp + 1e-6 and y(left).real < y(right).real
            ):
                print(
                    f"  G reversal {left:.7f} to {right:.7f}, {(y(right) - y(left)).real:+.5g} mS"
                )
    return used, turns


def measurements():
    fits = read(HERE / "fits.csv")
    controls = read(HERE / "controls.csv")
    assert len(fits) == len(controls) == 12
    for row in fits + controls:
        assert int(row["bound_hits"]) == 0
        if row["model"] == "Chu+C":
            print(row["plot"], row["source"], "misses", row["misses"], "flank", row["flank_misses"])
            if row["source"] == "sheet":
                assert int(row["misses"]) == int(row["flank_misses"]) == 0
    upper = [
        r for r in read(HERE / "shoulders.csv") if r["model"] == "Chu+C" and r["fold"] == "B_upper"
    ]
    assert len(upper) == 6 and all(float(r["gap_mS"]) < -0.30 for r in upper)
    for row in read(HERE / "effects.csv"):
        assert int(row["misses"]) == 0
        if row["source"] == "shunt":
            base = next(r for r in controls if r["plot"] == row["plot"] and r["model"] == "Chu+C")
            assert abs(float(row["C_pF"]) - float(base["C_pF"]) - 0.2) < 0.0001


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--paper", type=Path, default=HERE.parent / "paper" / "peters_richmond.csv")
    paper = parser.parse_args().paper
    measurements()
    print("case markers modes used_dy gap_mS turns(G,B) x_zero R_zero_ohm width")
    for file in ("witnesses", "combined", "extension", "tails"):
        for key, circuit in json.loads((HERE / f"{file}.json").read_text()).items():
            print(file, key, end=" ")
            if key in ("burke", "miller_burke", "jiao", "peters"):
                rows = [(c == "B", *r) for c in "GB" for r in axis.part(key, c, paper=paper)]
            elif key.startswith("1."):
                rows = axis.combined(float(key))
            else:
                rows = axis.combined(1.015, paper=paper)
            used, turns = check(rows, circuit, file == "tails" or key.endswith("_wide"))
            if file == "extension" or key == "four":
                assert used > 1
            else:
                assert used < 1


if __name__ == "__main__":
    main()
