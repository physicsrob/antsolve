"""Compare paired dipoles with FitzGerrell's measured site losses (NBS TN 1089).

Run from the checkout with python -m research.validation.nbs.replay.
The full sweep never uses a measured loss to choose a height or tune an input.
"""

import argparse
import csv
import math
import sys
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from multiprocessing import get_context
from pathlib import Path

import torch

from necneo import Modern
from necneo.design import PerfectGround
from necneo.solvers.problem import Conditions, Sampling, Voltage, Wires

HERE = Path(__file__).resolve().parent
Z0 = 100.0
DRIVES = (Voltage(1, 1.0), Voltage(4, 1.0))


@dataclass(frozen=True)
class Pair:
    mhz: int
    half_m: float
    radius_m: float
    pol: str
    distance_m: int
    measured_db: float

    @property
    def key(self):
        return (self.mhz, self.pol, self.distance_m)

    @property
    def scan_cm(self):
        return range(200, 601) if self.distance_m == 30 else range(100, 401)


def pairs():
    with (HERE / "site.csv").open() as source:
        for row in csv.DictReader(source):
            if (
                not row["half_length_mm"]
                or row["tip_radius_mm"] != row["base_radius_mm"]
            ):
                continue
            for pol in ("h", "v"):
                for d in (3, 10, 30):
                    yield Pair(
                        int(row["mhz"]),
                        float(row["half_length_mm"]) / 1000,
                        float(row["base_radius_mm"]) / 1000,
                        pol,
                        d,
                        float(row[f"{pol}_{d}m_db"]),
                    )


def transmission(y):
    """Both ends see 100 ohms. Include the current induced back at the transmitter."""
    eye = torch.eye(2, dtype=y.dtype)
    s = torch.linalg.solve(eye + Z0 * y, eye - Z0 * y)
    if not torch.isfinite(s).all() or torch.linalg.matrix_norm(s, ord=2) > 1.000001:
        raise ValueError("nonfinite or active scattering matrix")
    return -20 * math.log10(abs(s[1, 0].item())), abs((s[1, 0] - s[0, 1]).item())


def model(pair, factor=1, span_mm=10, radius_mm=None, *, solver=None, sampling=None):
    """Two identical straight dipoles. Keep the physical drive width fixed on refinement."""

    def point(x, z, s):
        xyz = (x, s, z) if pair.pol == "h" else (x, 0, z + s)
        return torch.tensor(xyz, dtype=torch.float64)

    def dipole(x, z):
        half_span = span_mm / 2000
        return tuple(
            point(x, z, s) for s in (-pair.half_m, -half_span, half_span, pair.half_m)
        )

    tx = dipole(0, 2)
    ends = tuple((i, i + 1) for i in (0, 1, 2, 4, 5, 6))
    radius = pair.radius_m if radius_mm is None else radius_mm / 1000
    radii = (torch.tensor(radius, dtype=torch.float64),) * 6
    if sampling is None:
        sampling = Sampling.from_counts((8, 1, 8) * 2, factor)
    elif factor != 1:
        raise ValueError("specify the sampling or a refinement factor")
    conditions = Conditions(ground=PerfectGround(), jump_positions=())
    if solver is None:
        solver = Modern()

    def sample(cm):
        wire = Wires(tx + dipole(pair.distance_m, cm / 100), ends, radii)
        system = solver.prepare(wire, sampling, pair.mhz * 1e6, conditions=conditions)
        return transmission(system.multiport(DRIVES).admittance_s)

    return sample


@torch.no_grad()
def predict(pair, heights=None):
    torch.set_num_threads(1)
    sample = model(pair)
    scan = [(cm, *sample(cm)) for cm in (pair.scan_cm if heights is None else heights)]
    cm, db, _ = min(scan, key=lambda result: result[1])
    return dict(
        mhz=pair.mhz,
        pol=pair.pol,
        separation_m=pair.distance_m,
        samples=len(scan),
        rx_cm=cm,
        loss_db=f"{db:.6f}",
        measured_db=pair.measured_db,
        error_db=f"{db - pair.measured_db:.6f}",
        max_s_asymmetry=f"{max(v[2] for v in scan):.3e}",
    )


@torch.no_grad()
def probe(pair, cm):
    """Vary one input at a time at the frozen nominal optimum, without rescanning."""
    torch.set_num_threads(1)
    base = model(pair)(cm)[0]
    variants = dict(
        refined=dict(factor=2), span5=dict(span_mm=5), span15=dict(span_mm=15)
    )
    if pair.mhz > 97:
        variants["radius2p4"] = dict(radius_mm=2.4)
    delta = {
        key: model(pair, **kwargs)(cm)[0] - base for key, kwargs in variants.items()
    }
    return dict(
        mhz=pair.mhz,
        pol=pair.pol,
        separation_m=pair.distance_m,
        rx_cm=cm,
        loss_db=f"{base:.6f}",
        **{
            f"{k}_delta_db": f"{delta[k]:.6f}" if k in delta else ""
            for k in ("refined", "span5", "span15", "radius2p4")
        },
    )


def output(rows):
    writer = None
    for row in rows:
        if writer is None:
            writer = csv.DictWriter(
                sys.stdout, fieldnames=list(row), lineterminator="\n"
            )
            writer.writeheader()
        writer.writerow(row)
        sys.stdout.flush()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--mhz", type=int, choices=sorted({p.mhz for p in pairs()}))
    group = parser.add_mutually_exclusive_group()
    group.add_argument(
        "--smoke", action="store_true", help="one height, for checking installation"
    )
    group.add_argument("--probe", type=Path, help="use rx_cm from a saved full sweep")
    args = parser.parse_args()
    selection = [p for p in pairs() if args.mhz in (None, p.mhz)]
    if args.smoke:
        one = predict(selection[0], [200])
        output([{k: v for k, v in one.items() if k not in ("error_db", "measured_db")}])
    elif args.probe:
        with args.probe.open() as data:
            heights = {
                (int(r["mhz"]), r["pol"], int(r["separation_m"])): int(r["rx_cm"])
                for r in csv.DictReader(data)
            }
        output(probe(p, heights[p.key]) for p in selection)
    elif args.jobs == 1:
        output(map(predict, selection))
    else:
        with ProcessPoolExecutor(args.jobs, mp_context=get_context("spawn")) as pool:
            output(pool.map(predict, selection))


if __name__ == "__main__":
    main()
