"""Does an accurate derivative on one mesh survive changes of the mesh?"""

import argparse
import csv
from math import pi
import sys

import numpy as np

# Keep the independent comparison executable in the separate SciPy environment.
FREQUENCIES = (299_792_458, 550_000_000)
STEPS = (1e-4, 5e-5)


def _spectral(length, hz):
    """Z at nested basis orders. Hold physical width and radius fixed."""
    from . import reference as r

    rho = 0.002 / length
    kappa = r.electrical_length(hz) * length / (2 * r.HALF_LENGTH_M)
    modes = (256, 512, 1024)
    high = r.high_integral(kappa, max(modes), r.CUTOFF, r.PANEL_ORDER, rho=rho)
    matrix = r.operator(kappa, high, r.BRANCH_ORDER, rho=rho)
    b = r.excitation(max(modes), fraction=(0.5 / 21) / length)
    return {n: 1 / (b[:n] @ np.linalg.solve(matrix[:n, :n], b[:n])) for n in modes}


def reference():
    for hz in FREQUENCIES:
        for frac in STEPS:
            step = 0.5 * frac
            lo, hi = (_spectral(0.5 + s * step, hz) for s in (-1, 1))
            for n in lo:
                slope = (hi[n] - lo[n]) / (2 * step)
                yield dict(
                    hz=hz,
                    modes=n,
                    step_m=step,
                    low_r_ohm=lo[n].real,
                    low_x_ohm=lo[n].imag,
                    high_r_ohm=hi[n].real,
                    high_x_ohm=hi[n].imag,
                    dr_ohm_m=slope.real,
                    dx_ohm_m=slope.imag,
                )


def measured_cases():
    from .meshes import dipole, feeder, graded

    for hz in FREQUENCIES:
        yield dipole(hz=hz)
        yield dipole(hz=hz, move="drive")
        yield dipole(hz=hz, move="tip")
        yield dipole(37, hz=hz)
        yield dipole(64, 6, hz=hz)
        yield from (
            s
            for s in graded()
            if s.case == "graded"
            and s.frequency_hz == hz
            and (s.count, s.parts) in {(24, 3), (64, 6)}
            and s.move == "tips"
        )
    for n in (1, 2, 4):
        yield feeder(n)


def _scale(points, length, doublet):
    """Stretch passive intervals only. Preserve the physical 1 V port."""
    from .meshes import WIDTH

    if doublet:
        return points * (1 + (length / 10 - 1) * points.new_tensor([1, 0, 0]))
    delta = points.sign() * (points.abs() - WIDTH / 2) * ((length - 0.5) / (0.5 - WIDTH))
    return points + delta


def derivative(s, method):
    import torch
    from antsolve.kernels import NEC2, Plan
    from .run import identify, solve

    p = Plan(s.model)
    feeder = s.case == "feeder50"
    x0 = 10.0 if feeder else 0.5

    def impedance(x):
        g = p.geometry(starts=_scale(p.starts, x, feeder), ends=_scale(p.ends, x, feeder))
        result = solve(p, g, method)
        if "abc" in result.currents:
            a, _, c = result.currents["abc"]
            current = a + c * torch.sinc(NEC2.two_pi * g.length / (2 * pi))
        else:
            current = result.currents["endpoints"].mean(-1)
        return 1 / torch.vdot(p.voltage, current)

    x = torch.tensor(x0, dtype=torch.float64, requires_grad=True)
    z = impedance(x)
    dr = torch.autograd.grad(z.real, x, retain_graph=True)[0].item()
    dx = torch.autograd.grad(z.imag, x)[0].item()
    numerical = []
    with torch.no_grad():
        for frac in STEPS:
            step = frac * x0
            numerical.append(((impedance(x0 + step) - impedance(x0 - step)) / (2 * step)).item())
    coarse, fine = numerical
    return dict(
        **identify(s, method),
        length_m=x0,
        r_ohm=z.real.item(),
        x_ohm=z.imag.item(),
        dr_ohm_m=dr,
        dx_ohm_m=dx,
        fd_coarse_r=coarse.real,
        fd_coarse_x=coarse.imag,
        fd_fine_r=fine.real,
        fd_fine_x=fine.imag,
    )


def measurements():
    import torch
    from .run import methods

    torch.set_num_threads(1)
    for s in measured_cases():
        for method in methods(s, include_rims=True):
            yield derivative(s, method)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", action="store_true")
    args = parser.parse_args()
    writer = None
    for row in reference() if args.reference else measurements():
        if writer is None:
            writer = csv.DictWriter(sys.stdout, fieldnames=list(row), lineterminator="\n")
            writer.writeheader()
        writer.writerow(row)


if __name__ == "__main__":
    main()
