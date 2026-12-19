"""Independent, CPU-only spectral controls. No simulator imports."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
import csv
import sys

from experiments.galerkin import pair_reference as pair, reference as tube


def measure(mhz):
    hz = int(mhz * 1e6)
    k = tube.electrical_length(hz)
    high = tube.high_integral(k, 1024, tube.CUTOFF, tube.PANEL_ORDER)
    matrix = tube.operator(k, high, tube.BRANCH_ORDER)
    results = []
    for gap in ((8, 16) if mhz in (270, 315) else (0,)):
        spacing = gap * 1e-3 / tube.HALF_LENGTH_M
        cross = pair.mutual(1024, k=k, spacing=spacing) if gap else None
        for n in (512, 1024):
            own = matrix[:n, :n]
            if gap:
                modes, _ = pair.modes_at_port(own, cross[:n, :n])
                r = pair.row("reference", modes, hz=hz, spacing=spacing)
            else:
                modes, _ = tube.currents(own)
                r = tube.row(
                    hz, "reference", modes, tube.CUTOFF, tube.PANEL_ORDER, tube.BRANCH_ORDER
                )
            fields = {}
            for angle in (90, 45):
                component = ("phi_" if angle == 90 else "theta_") if gap else ""
                for part in ("real", "imag"):
                    fields[f"e{angle}_{part}_v"] = r[f"e{angle}_{component}{part}_v"]
            results.append(
                dict(
                    mhz=mhz,
                    gap_mm=gap,
                    modes=n,
                    r_ohm=r["r_ohm"],
                    x_ohm=r["x_ohm"],
                    radiated_w=r["radiated_w"],
                    gain90_dbi=r["gain90_dbi"],
                    **fields,
                )
            )
    return results


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    with ProcessPoolExecutor(args.jobs) as pool:
        writer = None
        for rows in pool.map(measure, (250, 320, 450, 560, 270, 315)):
            if writer is None:
                writer = csv.DictWriter(sys.stdout, rows[0].keys(), lineterminator="\n")
                writer.writeheader()
            writer.writerows(rows)
