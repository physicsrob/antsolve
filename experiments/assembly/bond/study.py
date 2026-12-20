"""Rebuild the bonded and lifted antennas and save the measurements in SI units."""

from argparse import ArgumentParser
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigvalsh

from .model import CASES, geometry, solve
from .observations import circulation, continuity, radiation


def pack(z):
    """Encode complex observations as a final [real, imaginary] axis."""
    return np.stack((np.real(z), np.imag(z)), axis=-1).tolist()


def observe(case, directory):
    bodies = geometry(case)
    y, currents, residual = solve(bodies, directory)
    g = (y + y.conj().T) / 2
    values, vectors = np.linalg.eigh(g)
    weak = vectors[:, 0]
    cuts = continuity(bodies, currents)
    print(f"{case}: conductances {values}, rim {cuts['roof'][0]}, cut {cuts['cut'][0]}", flush=True)
    out = {
        "case": case,
        "edges": [b.surface.n for b in bodies],
        "residual": residual,
        "admittance": pack(y),
        "weak": pack(weak),
        "minimum_g": values[0],
        "cuts": {key: pack(z) for key, z in cuts.items()},
    }
    r = radiation(bodies, currents, weak)
    out["radiation"] = pack(r)
    out["power_ratios"] = eigvalsh(r[:3, :3], g).tolist()
    if case == "bonded":
        fine = radiation(bodies, currents, weak, polar=16, azimuth=48, order=6)
        out["radiation_fine"] = pack(fine)
    print(f"{case}: all-drive ratios {out['power_ratios']}", flush=True)
    for order in (3, 5) if case == "bonded" else (5,):
        h, displacement = circulation(bodies, currents, order)
        out[f"loop_{order}"] = pack([h, displacement])
        defect = abs(h - displacement - cuts["cut"][0]) / abs(y[:, 0]).max()
        print(
            f"{case}: order {order} H integral {h}, displacement {displacement}, relative defect {defect:.4g}",
            flush=True,
        )
    return out


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--case", nargs="+", choices=CASES, default=CASES)
    parser.add_argument("--directory", type=Path, default=Path(".build/bond"))
    args = parser.parse_args()
    for case in args.case:
        row = observe(case, args.directory / "matrices")
        path = args.directory / (case + ".json")
        path.write_text(json.dumps(row, allow_nan=False, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main()
