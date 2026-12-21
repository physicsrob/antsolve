"""Recompute wall comparisons from the stored observations with the standard library."""

import json
from math import fsum, isclose, isfinite, sin
from pathlib import Path

from . import control as c, edge


def independent_reference():
    """Check the one-dimensional reduction against both transverse field components."""

    def simpson(function, a, b, n):
        step = (b - a) / n
        return (
            step
            / 3
            * (
                function(a)
                + function(b)
                + fsum((2 if i % 2 == 0 else 4) * function(a + i * step) for i in range(1, n))
            )
        )

    def energy(x, y):
        p, m = y - c.A, y + c.A
        rp, rm = x * x + p * p, x * x + m * m
        return c.SCALE**2 * ((x / rp - x / rm) ** 2 + (p / rp - m / rm) ** 2)

    def at(y):
        return simpson(lambda x: energy(x, y), -c.WIDTH / 2, c.WIDTH / 2, 256)

    k = c.K_PER_HZ * c.FREQ
    factor = -1j * sin(k * c.HEIGHT) / c.ETA
    estimate = (
        factor * simpson(at, c.FRONT, c.BACK, 128),
        factor * (at(c.BACK) - at(c.FRONT)),
        k * c.HEIGHT * simpson(at, c.FRONT, c.BACK, 128) / (2 * c.ETA),
    )
    exact = c.reference(c.FREQ, 256)
    for alternate in (c.reference(c.FREQ, 128), estimate):
        assert max(abs(u / v - 1) for u, v in zip(alternate, exact, strict=True)) < 1e-8
    return exact


def compare(row):
    geo = c.geometry(row["counts"], row["spacing"])
    assert row["unknowns"] == geo["n"]
    assert row["condition_1norm"] > 0 and row["residual"] >= 0
    slope, motion, loss = c.reference(row["hz"], 256)
    result = {
        "air": abs(complex(*row["air"]) / slope),
        "air_y": abs(complex(*row["air_y"]) / motion),
        "material": abs(complex(*row["material"]) / slope - 1),
        "mixed": abs(complex(*row["mixed"]) / motion - 1),
        "loss": abs(row["heat_slope_W"] / loss - 1),
    }
    assert all(isfinite(x) for x in result.values())
    return result


def summarize(rows):
    print("Reference S [VA], T [VA/m], dP/dloss [W]", *independent_reference())
    print(
        "case unknowns condition residual Δdrive |air/S| |air_y/T| err_S err_T err_loss (last five in %)"
    )
    for name, row in rows.items():
        values = compare(row)
        print(
            name,
            row["unknowns"],
            *(f"{row[x]:.3g}" for x in ("condition_1norm", "residual", "excitation_change")),
            *(f"{100 * x:.4f}" for x in values.values()),
        )
    print("case work_nW coarse_volume_nW volume_nW mismatch_% volume_change_%")
    for name, row in rows.items():
        if "heat_W" in row:
            work, coarse, fine = (row[x] for x in ("heat_W", "volume_coarse_W", "volume_W"))
            assert min(work, coarse, fine) > 0 and all(isfinite(x) for x in (work, coarse, fine))
            print(
                name,
                *(f"{1e9 * x:.4f}" for x in (work, coarse, fine)),
                f"{100 * abs(fine / work - 1):.4f}",
                f"{100 * abs(coarse / fine - 1):.4f}",
            )
    if "mid" in rows and "order" in rows:
        a, b = rows["mid"], rows["order"]
        assert all(a[key] == b[key] for key in ("counts", "spacing", "hz"))
        assert b["order"] > a["order"]
        print("Relative changes with self quadrature")
        for key in ("material", "mixed"):
            print(key, abs(complex(*a[key]) / complex(*b[key]) - 1))
        print("loss", abs(a["heat_slope_W"] / b["heat_slope_W"] - 1))


def summarize_loops(rows):
    print("order Hz ||V^T L V|| ||V^T K V|| ||K|| K_loop/L_loop |air/S|_%")
    for row in rows:
        slope = c.reference(row["hz"], 256)[0]
        electric, magnetic = row["electric"], row["magnetic"]
        assert min(electric, magnetic, row["magnetic_unprojected"]) > 0
        print(
            row["order"],
            int(row["hz"]),
            *(
                f"{x:.5g}"
                for x in (
                    electric,
                    magnetic,
                    row["magnetic_unprojected"],
                    magnetic / electric,
                    100 * abs(complex(*row["air"]) / slope),
                )
            ),
        )


def summarize_prisms(observations, sample):
    first, *rows = sample
    expected = observations[first["case"]]["heat_W"]
    assert isclose(expected, first["work_W"], rel_tol=1e-8)
    values = {(row["degree"], row["depth"]): row["heat_W"] for row in rows}
    assert len(values) == len(rows) == 4
    assert all(0 < value < float("inf") for value in values.values())
    print("Prism integration, degree depth heat_nW mismatch_% change_vs_fine_%")
    for (degree, depth), heat in sorted(values.items()):
        print(
            degree,
            depth,
            f"{1e9 * heat:.5f}",
            f"{100 * (heat / expected - 1):+.5f}",
            f"{100 * (heat / values[6, 8] - 1):+.5f}",
        )
    print("Maximum change with depth, degree [%]")
    print(
        100 * max(abs(values[d, 4] / values[d, 8] - 1) for d in (5, 6)),
        100 * max(abs(values[5, n] / values[6, n] - 1) for n in (4, 8)),
    )


if __name__ == "__main__":
    edge.verify()
    rows = json.loads(Path(__file__).with_name("measurements.json").read_text())
    summarize(rows)
    summarize_loops(json.loads(Path(__file__).with_name("loops.json").read_text()))
    summarize_prisms(rows, json.loads(Path(__file__).with_name("prisms.json").read_text()))
