"""Generate the finite open-line and local current evidence."""

import argparse
import csv
from dataclasses import replace
from pathlib import Path

import numpy as np

from ...galerkin import reference
from . import pair

DRIVE = 10 / 401
STEP = 0.00025
DUAL = dict(tail=1, common=True)


def reductions(max_order):
    for m in sorted({0, 1, 2, 4, 8, 12, max_order}):
        if m <= max_order:
            yield f"M{m}", dict(angular=m), 2 * m + 1
    yield "cos+diff", dict(tail=2), 5
    yield "dual", DUAL, 5
    yield "cos+dual", dict(tail=2, common=True), 7


def tem_y(case, widths):
    """Ideal two-conductor line with the same rectangular voltage profiles."""
    v = case.kappa * np.asarray(widths) / case.length
    z = pair.ETA / np.pi * np.arccosh(case.spacing)
    return (np.tan(case.kappa) * np.sinc(v / np.pi) ** 2 + (np.sinc(2 * v / np.pi) - 1) / v) / z


def shifted(case, side, step=STEP):
    return replace(case, hz=case.hz * (1 + side * step))


def line(case, orders, m, *, compressed):
    """Opposite drives on a line resonant at the central frequency."""
    widths = [DRIVE, 2 * DRIVE, 10 / 101]
    k = case.kappa
    diff = {}
    delta = 0.0
    for side in (-1, 1):
        geometry = shifted(case, side)
        extra = DUAL if compressed else {}
        terms = pair.moments(geometry, max(orders), m, **extra)
        dx = pair.moments(geometry, max(orders), m, derivative=True, **extra)
        delta += side * tem_y(geometry, widths)
        for n in orders:
            spaces = [("dual", {}, 5)] if compressed else reductions(m)
            for label, options, rank in spaces:
                results = pair.solve(terms, widths, axial=n, derivative=dx, **options)
                key = n, label, rank
                currents = np.array([(s.y.imag, s.derivative.imag) for s in results])
                diff[key] = diff.get(key, 0.0) + side * currents

    for (n, label, rank), changes in diff.items():
        for i, (dy, dxy) in enumerate(changes):
            if i > 0 and (not compressed or n < max(orders)):
                continue
            z = 2 * STEP * k / dy
            ideal = 2 * STEP * k / delta[i]
            yield dict(
                length_m=case.length,
                x=case.spacing,
                width_m=widths[i],
                n=n,
                max_m=m,
                space=label,
                unknowns=rank * n,
                z_ohm=z,
                dz_dx_ohm=-z * dxy / dy,
                tem_drive_ohm=ideal,
                point_tem_ohm=pair.ETA / np.pi * np.arccosh(case.spacing),
            )


def lines():
    for x, m in ((1.1, 16), (2.0, 8), (5.0, 8)):
        long = pair.Pair(spacing=x, length=10.0)
        short = pair.Pair(spacing=x, length=1.0)
        yield from line(long, [64], m, compressed=False)
        high = 384 if x == 1.1 else 320
        yield from line(long, [128, 192, 256, high], m, compressed=True)
        yield from line(short, [96, 160], m, compressed=True)


def profile(s, at, *, charge=False):
    """Cosine coefficients for axial current or integrated end charge.

    In the charge case the omitted common factor 1/(j omega) cancels from
    relative errors. Divide positive orders by sqrt(2) for angular RMS.
    """
    matrix = s.primitive if charge else s.axial
    vector = matrix @ np.cos(reference.orders(matrix.shape[1]) * np.arcsin(at))
    vector[1:] /= np.sqrt(2)
    return vector


def discrepancy(a, b, at, *, charge=False):
    p = profile(a, at, charge=charge)
    ref = profile(b, at, charge=charge)
    return np.linalg.norm(np.pad(p, (0, len(ref) - len(p))) - ref) / np.linalg.norm(ref)


def mixed(a, b):
    """Modal response to +1 V over width g and -1 V over width 2g."""

    def combine(first, second):
        return 0.5 * (first - a.sign * second)

    c = replace(a, axial=combine(a.axial, b.axial), primitive=combine(a.primitive, b.primitive))

    def port(w):
        return reference.excitation(c.axial.shape[1], fraction=w / c.case.length) @ c.axial[0]

    power = combine(port(DRIVE), port(2 * DRIVE)).real
    return power, pair.radiation(c)


def local():
    case = pair.Pair()
    high, m = 72, 16
    for sign in (-1, 1):
        terms = pair.moments(case, high, m, sign)
        dx = pair.moments(case, high, m, sign, derivative=True)
        resolved = pair.solve(terms, [DRIVE, 2 * DRIVE], derivative=dx)
        ref = resolved[0]
        for n in (48, high):
            # Errors always use the finest unrestricted result, including
            # the rows that vary only the number of axial modes.
            spaces = list(reductions(m)) if n == high else [(f"M{m}", {}, 2 * m + 1)]
            for label, options, rank in spaces:
                if n == high and label == f"M{m}":
                    a, b = resolved
                else:
                    a, b = pair.solve(terms, [DRIVE, 2 * DRIVE], axial=n, derivative=dx, **options)
                power, radiated = mixed(a, b)
                defect = max(abs(pair.radiation(a) / a.y.real - 1), abs(radiated / power - 1))
                yield dict(
                    mode="common" if sign == 1 else "differential",
                    n=n,
                    max_m=m,
                    space=label,
                    unknowns=n * rank,
                    y_real_s=a.y.real,
                    y_imag_s=a.y.imag,
                    dy_dx_real_s=a.derivative.real,
                    dy_dx_imag_s=a.derivative.imag,
                    y_rel=abs(a.y / ref.y - 1),
                    dy_dx_rel=abs(a.derivative / ref.derivative - 1),
                    frozen_rel=abs(a.basis_term / a.derivative),
                    feed_current_rel=discrepancy(a, ref, 0.0),
                    mid_current_rel=discrepancy(a, ref, 0.5),
                    rim_current_rel=discrepancy(a, ref, 1 - case.rho),
                    rim_charge_rel=discrepancy(a, ref, 1 - 0.1 * case.rho, charge=True),
                    mixed_w=power,
                    max_power_defect_rel=defect,
                )


def audit():
    """Extra resolution at the smallest gap, plus a frequency-step control."""
    case = pair.Pair(length=10.0)
    denser = pair.Rule(branch=42, panel=20, split=5, smooth=160, rotated=32)
    spaces = (("M0", 0), ("M1", 1), ("cos+diff", 2), ("cos+dual", 3))
    for n, ppm in ((64, 125), (64, 250), (64, 500), (256, 250)):
        step = ppm * 1e-6
        changes = np.zeros((len(spaces), 2))
        defects = np.zeros(len(spaces))
        for side in (-1, 1):
            c = shifted(case, side, step)
            options = dict(rule=denser, tail=2, common=True)
            terms = pair.moments(c, n, 16, **options)
            dx = pair.moments(c, n, 16, derivative=True, **options)
            for i, (_, angular) in enumerate(spaces):
                a = pair.solve(terms, [DRIVE], angular=angular, derivative=dx)[0]
                changes[i] += side * np.array([a.y.imag, a.derivative.imag])
                defects[i] = max(defects[i], abs(pair.radiation(a, 64) / a.y.real - 1))
        for (label, _), (dy, dxy), defect in zip(spaces, changes, defects):
            z = 2 * step * case.kappa / dy
            yield dict(
                x=case.spacing,
                n=n,
                step_ppm=ppm,
                space=label,
                z_ohm=z,
                dz_dx_ohm=-z * dxy / dy,
                max_power_defect_rel=defect,
            )


def ends():
    """Separate axial refinement from the costlier full angular comparison."""
    case = pair.Pair()
    limit = 192
    for sign in (-1, 1):
        terms = pair.moments(case, limit, 16, sign, tail=2, common=True)
        resolved = pair.solve(terms, [DRIVE])[0]
        for n in (48, 72, 96, 128, limit):
            current = pair.solve(terms, [DRIVE], axial=n)[0] if n < limit else resolved
            end = profile(current, 1 - 0.1 * case.rho, charge=True)
            end[1:] *= np.sqrt(2)
            yield dict(
                mode="common" if sign == 1 else "differential",
                n=n,
                space="cos+dual",
                y_rel=abs(current.y / resolved.y - 1),
                feed_current_rel=discrepancy(current, resolved, 0.0),
                mid_current_rel=discrepancy(current, resolved, 0.5),
                rim_current_rel=discrepancy(current, resolved, 1 - case.rho),
                rim_charge_rel=discrepancy(current, resolved, 1 - 0.1 * case.rho, charge=True),
                front_to_mean_charge=abs(end.sum() / end[0]),
                back_to_mean_charge=abs(((-1) ** np.arange(len(end)) @ end) / end[0]),
            )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path)
    tables = {"lines": lines, "local": local, "audit": audit, "ends": ends}
    parser.add_argument("--table", choices=tables)
    args = parser.parse_args()
    args.destination.mkdir(exist_ok=True, parents=True)
    for name, rows in tables.items():
        if args.table is not None and args.table != name:
            continue
        with (args.destination / f"{name}.csv").open("w", newline="") as output:
            writer = None
            for row in rows():
                if writer is None:
                    writer = csv.DictWriter(output, fieldnames=row, lineterminator="\n")
                    writer.writeheader()
                writer.writerow(
                    {k: f"{v:.11g}" if isinstance(v, float) else v for k, v in row.items()}
                )


if __name__ == "__main__":
    main()
