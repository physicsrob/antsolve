"""Regenerate the 7 MHz stake evidence, or run a smaller smoke test with --check."""

import argparse
import csv
from dataclasses import replace
from pathlib import Path

import numpy as np

from . import cylinder, radiation, transmission, tube
from .transmission import AIR_WIRE, K, SOIL, SOIL_WIRE, contour, spatial


def close(a, b, rtol, atol=0):
    np.testing.assert_allclose(a, b, rtol=rtol, atol=atol)


def require(test, label):
    if not test:
        raise AssertionError(label)


def relative(value, reference):
    return np.linalg.norm(value - reference) / np.linalg.norm(reference)


def wires(quick):
    """Opposite-side reactions, one per local moment pair. No symmetrization."""
    a, b = AIR_WIRE, SOIL_WIRE
    table = []
    for eps in (1.0, 4.0, SOIL):
        z = contour(a, b, eps, 14, 128)
        reverse = contour(b, a, eps, 14, 128).T
        y = spatial(a, b, eps, 16, 10)
        other = spatial(b, a, eps, 16, 10).T
        rough = spatial(a, b, eps, 8, 8)
        close(z, y, 1e-9)
        close(reverse, other, 1e-9)
        close(z, reverse, 1e-11)
        close(y, other, 1e-11)
        if eps == 1:
            close(z, spatial(a, b, eps, 16, 12, homogeneous=True), 1e-10)
        jumps = np.maximum(transmission.boundary(a, eps, 16), transmission.boundary(b, eps, 16))
        require(max(jumps) < 1e-9, "boundary discontinuity")
        error = np.maximum(abs((z - y) / y), abs((reverse - other) / other))
        reciprocity = np.maximum(abs((z - reverse) / z), abs((y - other) / y))
        clipped = relative(spatial(a, b, eps, 16, 10, propagating_only=True), z)
        table.append(
            dict(
                eps_real=eps.real,
                eps_imag=eps.imag,
                coarse_error=max(abs((rough - z) / z).flat),
                moment_error=error.max(),
                reciprocity=reciprocity.max(),
                prop_only_error=clipped,
                tangential_E=jumps[0],
                tangential_H=jumps[1],
                normal_eps_E=jumps[2],
                normal_H=jumps[3],
            )
        )
    require(clipped > 1, "missing evanescent waves went undetected")
    # Differentiate the air-receiver block for a rigid downward translation of the soil wire.
    dz = contour(a, b, SOIL, 14, 128, depth_derivative=True)
    step = 1e-4

    def shift(meters):
        offset = np.array([0, 0, meters * K / (2 * np.pi)])
        moved = replace(b, a=tuple(b.a - offset), b=tuple(b.b - offset))
        return contour(a, moved, SOIL, 14, 128)

    close(dz, (shift(step) - shift(-step)) / (2 * step), 2e-8)
    if not quick:
        close(contour(a, b, SOIL, 22, 192), spatial(a, b, SOIL, 20, 12), 1e-11)
    return table


def matched(periods):
    """Rejoin a matched-medium tube. Both exterior rims have zero current."""
    air = np.array([0, 0.005, 0.1, 0.15, 1.0])
    soil = np.array([0, 0.005, 0.15, 0.8])
    i = 2 * (len(soil) - 1)
    expected = tube.direct(np.r_[-soil[::-1][:-1], air], 1, 32)
    expected[i:, i:] -= tube.direct(air, 1, 32)
    expected[i::-1, i::-1] -= tube.direct(soil, 1, 32)
    test = tube.interface(air, soil, 20, periods, 1)
    return relative(test[1:-1, 1:-1], expected[1:-1, 1:-1])


def current(surface, depth):
    z = surface.z
    i = np.searchsorted(z.x[::2], -depth, side="right") - 1
    return cylinder.shape((-depth - z.x[2 * i]) / z.h[i]) @ surface.line[z.id[i]]


def metrics(model, density, dofs, order, periods, impedance, slopes, surface):
    a, b = slopes
    accepted = (1 / impedance).real / 2
    up = radiation.upward(surface)
    down, _ = radiation.whole_plane(surface, periods=32)
    error = (accepted - up - down) / accepted
    require(abs(error) < 0.002, "power discrepancy")
    close(b / a, SOIL, 0.003)
    return dict(
        model=model,
        density=density,
        dofs=dofs,
        order=order,
        periods=periods,
        R_ohm=impedance.real,
        X_ohm=impedance.imag,
        air_real_A_m=a.real,
        air_imag_A_m=a.imag,
        soil_real_A_m=b.real,
        soil_imag_A_m=b.imag,
        slope_error=abs(b / (a * SOIL) - 1),
        accepted_mW=1e3 * accepted,
        up_mW=1e3 * up,
        down_mW=1e3 * down,
        power_residual=error,
    )


def stake(quick):
    rows, controls = [], []

    def control(name, value, units):
        controls.append(dict(check=name, real=value.real, imag=value.imag, unit=units))

    for density in [0.75] if quick else [1, 1.5, 2, 2.5]:
        s = cylinder.solve(density)
        capped = radiation.Surface.capped(s)
        rows.append(metrics("capped", density, s.dofs, 8, 0, s.impedance, s.slopes(), capped))
        control(f"depth_slope_{density}", s.dz_dlength, "ohm/m")
    close(s.impedance, 93.402 - 15.075j, 0.001)
    for density, order, periods in (
        [(0.75, 14, 24)]
        if quick
        else [(1, 16, 64), (1.5, 16, 64), (2, 16, 64), (2, 22, 64), (2, 16, 128), (2.5, 18, 96)]
    ):
        solved, nodes, amplitudes = tube.solve(density, order=order, periods=periods)
        open_tube = radiation.Surface.tube(nodes, amplitudes)
        z, slopes = solved["free"]
        rows.append(metrics("tube", density, len(nodes) - 2, order, periods, z, slopes, open_tube))
    close(z, s.impedance, 0.02)
    close(solved["physical"][0], z, 1e-7)
    require(
        abs(solved["equal"][1][0] / slopes[0] - 1) > 1, "equal slopes should spoil the local field"
    )
    control("tube_physical_minus_free", solved["physical"][0] - z, "ohm")
    control("tube_equal_minus_free", solved["equal"][0] - z, "ohm")
    control("tube_equal_air", solved["equal"][1][0], "A/m")

    slope = s.slopes()
    for label, eps, d in zip(("air", "soil"), (1, SOIL), slope):
        equivalent = -d / (2j * np.pi * 7e6)
        control(label + "_equivalent", 1e12 * equivalent, "pC/m")
        control(label + "_free", 1e12 * equivalent * eps.real / eps, "pC/m")

    cuts = [0, 0.5, 1, 1.5, 1.95, 2]
    leakage = []
    for depth, (ic, idisp) in zip(cuts, cylinder.leakage(s, -np.array(cuts))):
        i, j = current(capped, depth), current(open_tube, depth)
        close(ic + idisp, -i, 1e-10, 1e-15)
        leakage.append(
            dict(
                depth_m=depth,
                capped_real_mA=i.real * 1e3,
                capped_imag_mA=i.imag * 1e3,
                tube_real_mA=j.real * 1e3,
                tube_imag_mA=j.imag * 1e3,
                outward_cond_real_mA=ic.real * 1e3,
                outward_cond_imag_mA=ic.imag * 1e3,
                outward_disp_real_mA=idisp.real * 1e3,
                outward_disp_imag_mA=idisp.imag * 1e3,
            )
        )
    mismatch = matched(32)
    require(mismatch < 1e-4, "matched crossing")
    control("matched_32", mismatch, "relative")
    depth_ref = s
    if not quick:
        for n in (128, 256):
            control(f"matched_{n}", matched(n), "relative")
        for n in (16, 64, 128):
            down, tail = radiation.whole_plane(capped, order=18, periods=n)
            negative, _ = radiation.whole_plane(capped, order=18, periods=n, buried=False)
            control(f"plane_{n}", down * 1e3, "mW")
            control(f"tail_{n}", tail * 1e3, "mW")
            control(f"omit_buried_{n}", negative * 1e3, "mW")
        close(radiation.upward(capped), radiation.upward(capped, order=80), 1e-10)
        close(cylinder.heating(s), cylinder.heating(s, order=10), 1e-8)
        depth_ref = cylinder.solve(1.25)
        control("default", depth_ref.impedance, "ohm")
        for label, kwargs in (
            ("pml", dict(thickness=60, strength=5)),
            ("feed_half", dict(span=(0.1125, 0.1375))),
            ("feed_double", dict(span=(0.075, 0.175))),
            ("feed_lift", dict(span=(0.15, 0.20))),
            ("top_10m", dict(top=10.0)),
        ):
            control(label, cylinder.solve(1.25, **kwargs).impedance, "ohm")
        upper, lower = [
            tube.solve(1, length=length, order=16, periods=48)[0]["free"][0]
            for length in (2.005, 1.995)
        ]
        control("tube_centered_0.005", (upper - lower) / 0.01, "ohm/m")
    control("analytic", depth_ref.dz_dlength, "ohm/m")
    for step in [0.005] if quick else [0.02, 0.01, 0.005]:
        a, b = [
            cylinder.solve(0.75 if quick else 1.25, length=2 + sign * step).impedance
            for sign in (1, -1)
        ]
        centered = (a - b) / (2 * step)
        control(f"centered_{step}", centered, "ohm/m")
    close(centered, depth_ref.dz_dlength, 5e-6)

    boxes = []
    for domain in (
        [s] if quick else [s, cylinder.solve(1.25, extent=80), cylinder.solve(1.25, extent=120)]
    ):
        p = cylinder.balance(domain)
        close(p["plane_air"], p["plane_soil"], 1e-5)
        close(p["plane_soil"], p["heat"] + p["box_soil"], 1e-4)
        boxes.append(
            dict(
                radius_m=domain.extent,
                dofs=domain.dofs,
                R_ohm=domain.impedance.real,
                X_ohm=domain.impedance.imag,
                **{k + "_mW": v * 1e3 for k, v in p.items()},
            )
        )
    return dict(stake=rows, controls=controls, leakage=leakage, boxes=boxes)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    options = parser.add_mutually_exclusive_group()
    options.add_argument("--check", action="store_true", help="run smaller numerical checks")
    options.add_argument("--output", type=Path, help="write the five CSV evidence tables")
    args = parser.parse_args()
    data = dict(wires=wires(args.check), **stake(args.check))
    if args.output:
        args.output.mkdir(exist_ok=True, parents=True)
        for name, rows in data.items():
            with (args.output / (name + ".csv")).open("w", newline="") as handle:
                writer = csv.DictWriter(handle, fieldnames=rows[0], lineterminator="\n")
                writer.writeheader()
                for row in rows:
                    writer.writerow(
                        {k: v if isinstance(v, str) else f"{v:.11g}" for k, v in row.items()}
                    )
    for row in data["stake"]:
        print(
            f"{row['model']:8} {row['dofs']:6} dofs   {row['R_ohm']:.5f} {row['X_ohm']:+.5f}j ohm   "
            f"power residual {row['power_residual']:.2e}"
        )


if __name__ == "__main__":
    main()
