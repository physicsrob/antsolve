"""Replay a small source imbalance through measured, terminated Cambridge fixtures."""

import argparse
from pathlib import Path

import numpy as np

from .replay import leakage, load, originals


def phase_test(h, degrees):
    # Unit incident power. Third incident wave, if present, is zero.
    v = np.zeros(h.shape[-1], complex)
    v[0], v[1] = 1, -np.exp(1j * np.deg2rad(degrees))
    pair = (h @ (v / np.sqrt(2)))[:, :2]
    common = abs(pair.sum(axis=1)) ** 2 / 2
    differential = abs(pair[:, 0] - pair[:, 1]) ** 2 / 2
    np.testing.assert_allclose(
        common + differential, np.linalg.norm(pair, axis=1) ** 2, atol=1e-15, rtol=1e-13
    )
    result = 10 * np.log10(common / (common + differential))
    if degrees == 0:
        np.testing.assert_allclose(result, leakage(h), rtol=1e-12, atol=1e-12)
    return result


def main(folder):
    originals(folder, False)
    readings = {}
    for n in (2, 3):
        f, _, direct, reciprocal = load(folder, n)
        keep = f <= 1e9
        if keep.sum() != 102:
            raise ValueError("unexpected grid")
        for direction, h in (("S21", direct), ("S12", reciprocal)):
            for phase in (0, -2, 2):
                readings[n, direction, phase] = phase_test(h[keep], phase)
    print(
        "Phase offset, path, median common fraction (dB) for two and three wires, difference of medians, higher on three wires"
    )
    for phase in (0, -2, 2):
        for direction in ("S21", "S12"):
            two, three = (readings[n, direction, phase] for n in (2, 3))
            a, b = np.median(two), np.median(three)
            print(
                f"{phase:+d} deg {direction}  {a:.2f}  {b:.2f}  {b - a:+.2f}  {sum(three > two)}/{len(two)}"
            )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="verified files from modes.replay")
    main(parser.parse_args().folder)
