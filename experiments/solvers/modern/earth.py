"""Run both wire equations for the registered horizontal-dipole ground checks."""

from argparse import ArgumentParser
from dataclasses import replace
from functools import cache
from itertools import product
from math import pi

import torch

from experiments.galerkin import meshes
from experiments.solvers.modern.programs import field_power
from experiments.solvers.validation.controls import collect, write
from necneo import Modern, NEC2
from necneo.design import PerfectGround
from necneo.kernels import somnec
from necneo.solvers.problem import Conditions, Sampling, Voltage, Wires

MHZ = 300
CUTS = ((12, 3), (24, 6), (48, 12))
SOIL = (13.0, 0.005)


@cache
def table():
    return somnec.generate(*SOIL, MHZ)


def model(mm, n, p):
    base = meshes.dipole(n, p, hz=MHZ * 1e6).model
    wires = tuple(
        replace(w, a=(w.a[2], 0, mm * 0.001), b=(w.b[2], 0, mm * 0.001)) for w in base.wires
    )
    return Wires.from_model(replace(base, wires=wires)), Sampling.from_counts((n, p, n), 1)


def measure(case):
    height, gn, (n, parts) = case
    wires, sampling = model(height, n, parts)
    conditions = Conditions(
        ground=PerfectGround() if gn == 1 else SOIL,
        sommerfeld_table=table() if gn == 2 else None,
    )
    rows = []
    for solver in (NEC2(), Modern()):
        system = solver.prepare(wires, sampling, MHZ * 1e6, conditions=conditions)
        response = system.excite((Voltage(1, 1.0),))
        y = response.port_currents_a.item()
        low, air = (field_power(response, m, True) for m in (16, 32))
        theta = torch.tensor([60.0, 37.0], dtype=torch.float64) * pi / 180
        t, p = response.far_field(theta, theta.new_tensor([pi / 2, 0.0]))
        ep, et = p[0].item(), t[1].item()
        rows.append(
            dict(
                height_mm=height,
                gn=gn,
                arm=n,
                drive=parts,
                solver=solver.name,
                r_ohm=(1 / y).real,
                x_ohm=(1 / y).imag,
                accepted_w=y.real / 2,
                air_w=air,
                earth_w=y.real / 2 - air,
                phi_real_v=ep.real,
                phi_imag_v=ep.imag,
                theta_real_v=et.real,
                theta_imag_v=et.imag,
                angular_change=abs(low / air - 1),
            )
        )
    return rows


def errors(row, ref):
    """Relative errors in impedance, the complex field vector and integrated air power."""

    def impedance(data):
        return complex(float(data["r_ohm"]), float(data["x_ohm"]))

    names = ("phi_real_v", "phi_imag_v", "theta_real_v", "theta_imag_v")
    field = sum((float(row[k]) - float(ref[k])) ** 2 for k in names)
    scale = sum(float(ref[k]) ** 2 for k in names)
    return (
        abs(impedance(row) / impedance(ref) - 1),
        (field / scale) ** 0.5,
        abs(float(row["air_w"]) / float(ref["air_w"]) - 1),
    )


def cases():
    return product((100, 250, 500), (1, 2, 0), CUTS)


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--jobs", type=int, default=1)
    write(collect(measure, cases(), p.parse_args().jobs))
