"""Replay simulated and measured Cambridge receiver waves. Use --originals to verify the data."""

import argparse
import csv
from pathlib import Path

import numpy as np

from ..modes.replay import load, originals

HERE = Path(__file__).resolve().parent
GRID = np.arange(0, 101, 10)


def observed(folder):
    """Transform verified CAM.65674 S21 and S12 paths to complex linear units."""
    originals(folder, False)
    for n in (2, 3):
        hz, _, forward, reverse = load(folder, n)
        for i in GRID:
            for r, c in np.ndindex(n, n):
                a, b = forward[i, r, c], reverse[i, r, c]
                yield n, i, hz[i], n + r + 1, c + 1, a.real, a.imag, b.real, b.imag


def blocks(rows, n, grid, *, measured=False):
    """Require one complete matrix per requested frequency in receiver-row order."""
    size = n if measured else 2 * n
    data = rows[rows[:, 0] == n].reshape(len(grid), size, size, -1)
    i, r, c = np.meshgrid(grid, np.arange(size), np.arange(size), indexing="ij")
    expected = (i, 50e6 + i * (15e9 - 50e6) / 1600, r + 1 + (n if measured else 0), c + 1)
    np.testing.assert_array_equal(data[..., 1:5], np.stack(expected, axis=-1))
    if not np.isfinite(data).all():
        raise ValueError("nonfinite entries")
    primary = data[..., 5] + 1j * data[..., 6]
    if measured:
        return primary, data[..., 7] + 1j * data[..., 8]
    return primary


def through(s):
    n = s.shape[-1] // 2
    mirror = np.r_[n : 2 * n, 0:n]
    other = s[:, mirror][:, :, mirror]
    worst = np.max(np.linalg.svd(s, compute_uv=False))
    reciprocal = abs(s - s.transpose(0, 2, 1)).max()
    symmetry = abs(s - other).max()
    print(
        f"{n} wires, max singular value {worst:.10g}, reciprocity {reciprocal:.2g}, mirror {symmetry:.2g}"
    )
    if worst > 1 + 1e-8 or max(reciprocal, symmetry) > 1e-8:
        raise ValueError("check numerical passivity, reciprocity and launch symmetry")
    return s[:, n:, :n]


def receive(h, phase=0.0):
    """Common and differential received waves, excluding any third output."""
    v = np.array([1, -np.exp(1j * np.deg2rad(phase))]) / np.sqrt(2)
    y = h[:, :2, :2] @ v
    c, d = (y @ np.array([[1, 1], [1, -1]]) / np.sqrt(2)).T
    level = abs(c) / np.hypot(abs(c), abs(d))
    with np.errstate(divide="ignore"):
        return c, d, 20 * np.log10(level)


def report(folder, readings, *, controls=("mesh", "order")):
    def read(name):
        return np.loadtxt(folder / f"{name}.csv", delimiter=",", skiprows=1)

    nominal = read("nominal")
    for n in (2, 3):
        h = through(blocks(nominal, n, GRID))
        measured = blocks(readings, n, GRID, measured=True)
        c, d, level = receive(h)
        if n == 2 and max(abs(c / d)) > 1e-10:
            raise ValueError("conversion on symmetric control")
        for label, other in zip(("forward", "reciprocal"), measured, strict=True):
            a, b, db = receive(other)
            print(
                f"  {label}, mean absolute errors in H, d, c, c/d",
                *[
                    f"{np.mean(abs(delta)):.6g}"
                    for delta in (h - other, d - b, c - a, c / d - a / b)
                ],
            )
            if n == 3:
                print(
                    f"  common fraction dB, mean absolute error {np.mean(abs(level - db)):.2f}, max {max(abs(level - db)):.2f}"
                )
        for phase in (0, -2, 2):
            levels = [np.median(receive(m, phase)[-1]) for m in (h, *measured)]
            print(
                f"  {phase:+} degrees, median dB, model / forward / reciprocal",
                *[f"{v:.2f}" if v > -200 else "zero" for v in levels],
            )
        if n == 3:
            print("index, common fraction dB, model / forward / reciprocal")
            for i, *values in zip(GRID, level, *(receive(m)[-1] for m in measured), strict=True):
                print(f"  {i:3}", *(f"{v:7.2f}" for v in values))
            for name in controls:
                h2 = through(blocks(read(name), n, GRID[::5]))
                c2, d2, level2 = receive(h2)
                print(
                    f"  {name} max movements in H, c/d, common fraction dB",
                    *[
                        f"{max(abs(delta.ravel())):.5g}"
                        for delta in (h2 - h[::5], c2 / d2 - (c / d)[::5], level2 - level[::5])
                    ],
                )


def terminal_report(path):
    """Reproduce the historical current estimate and compare the field estimates."""
    import json
    from experiments.lab.bench import check

    original = check.predictions()
    scores = check.compare(original, json.loads((check.HERE / "trace.json").read_text()))
    measured = {row["station"]: check.reflection(row["observed"]) for row in scores}
    cases = {(phase, "nominal") for phase in check.STATIONS} | {(1.0, "axial"), (1.0, "angular")}
    errors = []
    print("trial, beta h, change from current fit via E / joint, errors via I / E / joint")
    for row in check.read(path):
        trial = row.pop("trial")
        phase = float(row["beta_h"])
        cases.remove((phase, trial))
        if not all(np.isfinite(float(v)) for v in row.values()):
            raise ValueError("nonfinite terminal record")
        gamma = np.array(
            [
                complex(float(row[key + "_real"]), float(row[key + "_imag"]))
                for key in ("current", "field", "joint")
            ]
        )
        np.testing.assert_allclose(gamma[0], original[phase, trial]["gamma"], atol=1e-7, rtol=0)
        delta = abs(gamma[1:] - gamma[0])
        error = abs(gamma - measured[phase])
        print(f"  {trial} {phase:.1f}", *[f"{v:.5f}" for v in (*delta, *error)])
        if trial == "nominal":
            errors.append(error)
    if cases:
        raise ValueError("missing terminal records")
    print("  RMS errors", np.sqrt(np.mean(np.square(errors), axis=0)))
    print("  misses at 0.05", np.sum(np.array(errors) > check.TOLERANCE, axis=0))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--originals", type=Path)
    cli.add_argument("--save", type=Path)
    cli.add_argument("--mesh-only", action="store_true", help="skip the integration-order record")
    cli.add_argument("--predictions", type=Path, default=HERE)
    args = cli.parse_args()
    if args.save:
        if not args.originals:
            cli.error("use --save with --originals")
        with args.save.open("x", newline="") as dst:
            writer = csv.writer(dst, lineterminator="\n")
            writer.writerow(
                ("wires", "index", "hz", "receive", "send", "s21_re", "s21_im", "s12_re", "s12_im")
            )
            writer.writerows(observed(args.originals))
    else:
        records = np.loadtxt(HERE / "measurements.csv", delimiter=",", skiprows=1)
        if args.originals:
            np.testing.assert_allclose(records, list(observed(args.originals)), atol=1e-14, rtol=0)
        controls = ("mesh",) if args.mesh_only else ("mesh", "order")
        report(args.predictions, records, controls=controls)
        terminal_report(args.predictions / "terminal.csv")
