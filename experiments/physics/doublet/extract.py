"""Save the missing unequal-arm cuts in the format of experiments.bends.tem."""

import argparse
from pathlib import Path

from ...bends import geometry, surface, tables, tem

# The original five checks plus straight-span cuts displaced from the turns.
HEIGHTS = sorted(
    (*tem.HEIGHTS, 1.005, 1.025, 1.055, 1.105, 1.30, 1.70, 14.30, 14.70, 14.89, 14.94, 14.97, 14.99)
)


def cuts(exchange):
    tube = geometry.doublet(level=1, exchange=exchange)
    sol = surface.solve(surface.integrate(tube, m=2, threads=1))
    print(exchange, sol.unknowns, sol.z, sol.residual, flush=True)
    for z in HEIGHTS:
        for side in (-1, 1):
            current, cosines, sines = tem.sample(sol, z, side)
            row = dict(
                exchange_m=exchange,
                level=1,
                z_m=z,
                y_mm=25 * side,
                iz_real_a=current.real,
                iz_imag_a=current.imag,
            )
            for prefix, terms in (("c", cosines), ("s", sines)):
                for j, value in enumerate(terms, 1):
                    row[f"{prefix}{j}_real"] = value.real
                    row[f"{prefix}{j}_imag"] = value.imag
            yield row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    records = [row for exchange in (0.005, 1) for row in cuts(exchange)]
    tables.save(args.output, "cuts", records)


if __name__ == "__main__":
    main()
