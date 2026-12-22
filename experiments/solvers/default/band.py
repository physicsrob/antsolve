"""Predict impedance, complex fields and sphere power against a separate cylinder model."""

from argparse import ArgumentParser
from dataclasses import replace
from math import pi
from pathlib import Path

import torch

from compatibility.validation.mesh.evaluate import sphere
from experiments.galerkin import compare, meshes
from experiments.solvers.validation.controls import collect, write
from antsolve import DefaultSolver, NEC2
from antsolve.kernels import NEC2 as constants
from antsolve.solvers.problem import Sampling, Voltage, Wires

ROOT = Path(__file__).with_name("evidence")
CUTS = ((24, 3), (48, 6), (96, 12))


def cases():
    for ref in compare.read("spectrum", ROOT):
        if int(ref["modes"]) == 1024:
            for n, p in CUTS:
                yield ref, n, p


def model(hz, gap_mm, n, p):
    m = meshes.dipole(n, p, hz=hz).model
    if not gap_mm:
        return m
    wires = tuple(
        replace(
            w,
            tag=w.tag + 3 * j,
            a=(w.a[2], 0, gap_mm * 0.001 * j),
            b=(w.b[2], 0, gap_mm * 0.001 * j),
        )
        for j in (0, 1)
        for w in m.wires
    )
    return replace(m, wires=wires)


def driven(solver, m):
    points = Wires.from_model(m)
    counts = tuple(w.n for w in m.wires)
    sampling = Sampling.from_counts(counts, 1)
    system = solver.prepare(points, sampling, m.f * 1e6)
    # A uniform 1 V rise across the same whole driven span in every mesh.
    return system.excite((Voltage(1, 1.0),))


def sphere_w(response, order):
    t, p, w = sphere(order)
    et, ep = response.far_field(torch.from_numpy(t), torch.from_numpy(p))
    return (torch.from_numpy(w) @ (et.abs().square() + ep.abs().square())).item() / (
        2 * constants.eta
    )


def observables(response, pair):
    z = 1 / response.port_currents_a.item()
    low, far = (sphere_w(response, n) for n in (12, 24))
    x = torch.tensor([pi / 2, pi / 4], dtype=torch.float64)
    t, p = response.far_field(x, x.new_tensor([pi / 2 if pair else 0.0, 0.0]))
    e90 = (p[0] if pair else t[0]).item()
    e45 = t[1].item()
    return dict(
        r_ohm=z.real,
        x_ohm=z.imag,
        radiated_w=far,
        angular_change=abs(1 - low / far),
        e90_real_v=e90.real,
        e90_imag_v=e90.imag,
        e45_real_v=e45.real,
        e45_imag_v=e45.imag,
    )


def errors(read, ref):
    def phasors(row):
        return [complex(float(row[f"e{k}_real_v"]), float(row[f"e{k}_imag_v"])) for k in (90, 45)]

    x, y = phasors(read), phasors(ref)
    dz = abs(compare.z(read) / compare.z(ref) - 1)
    de = (
        sum(abs(v - w) ** 2 for v, w in zip(x, y, strict=True)) / sum(abs(v) ** 2 for v in y)
    ) ** 0.5
    dp = abs(float(read["radiated_w"]) / float(ref["radiated_w"]) - 1)
    return dict(z_pct=100 * dz, field_pct=100 * de, power_pct=100 * dp)


@torch.no_grad()
def measure(case):
    ref, n, p = case
    mhz, gap = int(ref["mhz"]), int(ref["gap_mm"])
    m = model(mhz * 1_000_000, gap, n, p)
    rows = []
    for solver in (NEC2(), DefaultSolver()):
        response = driven(solver, m)
        read = observables(response, bool(gap))
        rows.append(
            dict(
                mhz=mhz, gap_mm=gap, arm=n, drive=p, solver=solver.name, **read, **errors(read, ref)
            )
        )
    return rows


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    write(collect(measure, cases(), parser.parse_args().jobs))
