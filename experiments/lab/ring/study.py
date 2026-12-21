"""Reproduce the surface-charge predictions or check the frozen table without SciPy."""

import argparse
import csv
import math
from pathlib import Path

HERE = Path(__file__).parent
TABLE = HERE / "predictions.csv"
RADII = (4, 8, 16, 32)
LEVELS = ((12, 80), (24, 80), (24, 144))


def kernel_check():
    """Differentiate the three-dimensional Coulomb integrand before integration."""
    from scipy.integrate import quad
    from .charge import azimuth

    worst = 0.0
    for mode in (0, 1):
        for radius, a, b, angle, offset in (
            (4, 1, 1, 2, 0.02),
            (8, 2, 1, 1.1, 0.7),
            (32, 1, 2, 1.3, 0.32),
        ):
            r = radius + a * math.cos(angle)
            s = radius + b * math.cos(angle + offset)
            z = a * math.sin(angle) - b * math.sin(angle + offset)

            def integrand(phi, derivative):
                gap = 2 * math.sin(phi / 2) ** 2
                d2 = (r - s) ** 2 + z**2 + 2 * r * s * gap
                kernel = 2 * math.cos(mode * phi) / math.sqrt(d2)
                if derivative:
                    proj = (r - s + s * gap) * math.cos(angle) + z * math.sin(angle)
                    return -kernel * proj / d2
                return kernel

            for i, value in enumerate(azimuth(radius, a, b, angle, offset, mode)):
                reference = quad(integrand, 0, math.pi, args=(i,), epsabs=2e-12, epsrel=2e-12)[0]
                worst = max(worst, abs(reference - value))
    if not worst < 2e-10:
        raise ValueError(f"Coulomb kernel discrepancy {worst}")
    print(f"Direct Coulomb integral and derivative, worst absolute error {worst:.3g}")


def calculate():
    from .charge import response

    for mode in (1, 0):
        for radius in RADII:
            for size, order in LEVELS:
                air, coated = (
                    response(radius, eps, mode=mode, size=size, order=order) for eps in (1, 2.3)
                )
                yield dict(
                    mode=mode,
                    radius=radius,
                    size=size,
                    order=order,
                    air=air.g,
                    air_first=air.h,
                    coated=coated.g,
                    coated_first=coated.h,
                    loading=air.g - coated.g,
                    air_relaxed=air.relaxed,
                    coated_relaxed=coated.relaxed,
                    loading_relaxed=air.relaxed - coated.relaxed,
                    air_charge=air.charge_cosine,
                    coated_charge=coated.charge_cosine,
                    minimum_energy=min(air.minimum_energy, coated.minimum_energy),
                    asymmetry=max(air.asymmetry, coated.asymmetry),
                )


def verify(rows):
    expected = [(m, r, *level) for m in (1, 0) for r in RADII for level in LEVELS]
    if len(rows) != len(expected):
        raise ValueError("Incomplete bend series")
    previous = None
    maximum = 0.0
    for row, key in zip(rows, expected):
        if tuple(row[k] for k in ("mode", "radius", "size", "order")) != key:
            raise ValueError(f"Expected case {key}")
        if not all(math.isfinite(x) for x in row.values()):
            raise ValueError("Nonfinite prediction")
        if row["minimum_energy"] <= 0 or not 0 <= row["asymmetry"] < 1e-8:
            raise ValueError("Nonpositive or nonreciprocal charge work")
        for state in ("air", "coated"):
            if not 0 < row[state + "_relaxed"] <= row[state]:
                raise ValueError("Angular relaxation raised the energy")
        for suffix in ("", "_relaxed"):
            delta = row["air" + suffix] - row["coated" + suffix]
            if not (delta > 0 and abs(delta - row["loading" + suffix]) < 1e-12):
                raise ValueError("Incorrect loading")
        if key[2:] != LEVELS[0]:
            maximum = max(maximum, *(abs(row[k] - previous[k]) for k in list(row)[4:-2]))
        if key[2:] == LEVELS[-1]:
            print(
                f"m={key[0]}, R/a={key[1]:2}  D={row['loading']:.10f}  "
                f"relaxed={row['loading_relaxed']:.10f}  q1={row['coated_charge']:+.6f}"
            )
        previous = row
    if not maximum < 1e-8:
        raise ValueError(f"Refinement change {maximum}")
    print(f"Maximum change in potentials and first charge coefficients {maximum:.3g}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", type=Path, help="Compute and save a new table")
    opts = parser.parse_args()
    if opts.write:
        kernel_check()
        rows = list(calculate())
        verify(rows)
        with opts.write.open("w", newline="") as file:
            writer = csv.DictWriter(file, fieldnames=rows[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    else:
        with TABLE.open() as f:
            verify([{k: float(v) for k, v in row.items()} for row in csv.DictReader(f)])


if __name__ == "__main__":
    main()
