"""Shack impedance and elevation cuts of a doublet with two routed conductors."""

import csv
import sys

import torch

from antsolve.compat import solve  # original station sweep
from . import Soil
from .antennas import doublet

# Nominal band in metres, lower and upper frequencies in MHz, sample count.
BANDS = ((40, 7.0, 7.3, 13), (20, 14.0, 14.35, 15), (10, 28.0, 29.7, 35))


def frequencies_hz():
    return 1e6 * torch.cat(
        [torch.linspace(lo, hi, n, dtype=torch.float64, device="cpu") for _, lo, hi, n in BANDS]
    )


@torch.no_grad()
def sweep(wires, drive, *, mesh=None):
    """Take two elevation cuts every degree. The lowest elevation wins a tie."""
    hz = frequencies_hz()
    soil = Soil(epsilon_r=13, conductivity_s_per_m=0.005)
    s = solve(
        wires,
        drive,
        ground=soil,
        frequency_hz=hz,
        mesh=mesh,
        max_length_m=0.25 if mesh is None else None,
    )
    azimuth = torch.tensor([60, 90], device="cpu")
    elevation = torch.arange(91, device="cpu")
    gain = s.gain(azimuth_deg=azimuth[:, None], elevation_deg=elevation)
    peak, i = gain.max(dim=-1)
    peak_dbi = 10 * peak.log10()
    z = s.impedance_ohm
    return {
        "band_m": [band for band, _, _, n in BANDS for _ in range(n)],
        "MHz": (hz / 1e6).tolist(),
        "R_ohm": z.real.tolist(),
        "X_ohm": z.imag.tolist(),
        "accepted_W": s.accepted_power_w.tolist(),
        "gain_60_15": gain[:, 0, 15].tolist(),
        "peak_60_dBi": peak_dbi[:, 0].tolist(),
        "el_60_deg": elevation[i[:, 0]].tolist(),
        "peak_90_dBi": peak_dbi[:, 1].tolist(),
        "el_90_deg": elevation[i[:, 1]].tolist(),
    }


def report(out, table, **labels):
    if out is None:
        out = csv.writer(sys.stdout, lineterminator="\n")
        out.writerow([*labels, *table])
    for row in zip(*table.values(), strict=True):
        out.writerow([*labels.values(), *(f"{v:.13g}" for v in row)])
    return out


if __name__ == "__main__":
    torch.set_num_threads(1)
    report(None, sweep(*doublet()))
