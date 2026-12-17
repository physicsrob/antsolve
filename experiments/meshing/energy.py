"""Audit both full-sphere power integrals for the frozen free-space candidates."""

import argparse
import cmath
import csv
from hashlib import sha256
from pathlib import Path

from necneo.design import solve
from necneo.design.diagnostics import power_balance
from .search import cases, write_rows
from .steps import layouts

# Initial search at 201e498 and follow-up at b32cef3.
HASHES = {
    "search": "386697d17105f76b10be777fbad83928dd457c000bfbd4d9ff3688fd1528b96a",
    "steps": "95a9920bc07a0a41e11adf1e8aee0340c9fd66dbb542fd22762f238b068ce79b",
}


def _candidates(study):
    raw = (Path(__file__).parent / "evidence" / f"{study}.csv").read_bytes()
    if sha256(raw).hexdigest() != HASHES[study]:
        raise ValueError(f"Expected the frozen observations in {study}.csv")
    return {
        (r["family"], r["geometry"], int(r["factor"]), float(r["hz"])): r
        for r in csv.DictReader(raw.decode("ascii").splitlines())
        if r["factor"] == r["parts"] and int(r["factor"]) <= 4 and r["family"] != "doublet_soil"
    }


def record(path, *, steps=False):
    candidates = _candidates("steps" if steps else "search")
    records = []
    for case, label, x in (layouts() if steps else cases()):
        if case.ground is not None:
            continue
        az, el = case.direction or (0.0, 0.0)
        for k in range(1, 5):
            s = solve(
                *case.layout(*x),
                frequency_hz=case.frequency_hz,
                mesh=case.mesh(factor=k, drive_parts=k),
            )
            size = len(s.mesh.segments)
            balance = power_balance(s, orders=(24, 48))
            columns = (
                s.frequency_hz,
                s.impedance_ohm,
                s.gain(azimuth_deg=az, elevation_deg=el),
                balance.accepted_w,
                balance.coarse_far_w,
                balance.far_w,
                balance.residual_w,
                balance.quadrature_change_w,
            )
            for hz, z, gain, accepted, coarse, far, residual, change in zip(
                *(v.flatten().tolist() for v in columns), strict=True
            ):
                key = case.name, label, k, hz
                frozen = candidates.pop(key)
                if int(frozen["segments"]) != size:
                    raise ValueError(f"Unexpected mesh size for {key}")
                reference = complex(float(frozen["resistance_ohm"]), float(frozen["reactance_ohm"]))
                pairs = (
                    (z, reference),
                    (gain, float(frozen["gain"])),
                    (accepted, float(frozen["accepted_w"])),
                )
                if accepted <= 0 or not all(cmath.isclose(a, b, rel_tol=1e-7) for a, b in pairs):
                    raise ArithmeticError(f"Disagreement with frozen candidate {key}")
                records.append(
                    dict(
                        family=case.name,
                        geometry=label,
                        factor=k,
                        hz=hz,
                        accepted_w=accepted,
                        coarse_far_w=coarse,
                        far_w=far,
                        residual_w=residual,
                        quadrature_change_w=change,
                        residual_fraction=residual / accepted,
                        quadrature_fraction=change / accepted,
                    )
                )
    if candidates:
        raise ValueError(f"Missing observations for {list(candidates)}")
    write_rows(path / ("steps_energy.csv" if steps else "energy.csv"), records)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="existing output directory")
    parser.add_argument("--steps", action="store_true", help="use the follow-up mesh counts")
    args = parser.parse_args()
    record(args.directory, steps=args.steps)
