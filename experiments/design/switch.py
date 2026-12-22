"""Post hoc KH checks at the frozen 4× doublet selection. Write CSV to stdout."""

import csv
import math
import sys

import torch

from antsolve.kernels import NEC2, Plan

from .problems import PROBLEMS
from .rebuild import frequencies, readout, rebuild, training

# Zero-based indices in rebuild order. Test both source/observer directions.
PAIR = (28, 143)
HIGH = 28.4


def crossing(point, axis):
    """Signed offset to one wavelength for the left arm and positive-y feeder."""
    arm, guide = point
    a, b = 28.5 / 40, 27.5 / 36
    dx = a * arm + 3 + b * (guide - 3)
    dz = 15 - (2 + 9 * b)
    limit = math.sqrt(NEC2.wavelength(HIGH) ** 2 - dz**2 - 0.1**2 - 0.001**2)
    return (limit - dx) / (a, b)[axis]


def probe(point, axis, delta, parts, mhz):
    values = list(point)
    values[axis] += delta
    model = rebuild("doublet", values, 4, parts, mhz)
    gain = readout("doublet", model, balance=False)[0]
    plan = Plan(model)
    g = plan.geometry()
    # Independently count every direct and reflected KH comparison. All wire
    # radii here are identical. The source projection drops out of the norm.
    source = torch.stack((g.center, g.center * g.center.new_tensor([1, 1, -1])))
    diff = g.center[:, None, :] - source[:, None, :, :]
    far = (diff.square().sum(-1) + g.radius[:, None].square()).sqrt() >= plan.kh
    if mhz == HIGH:
        # Only the far branch drops the sine term for these two directed pairs.
        i, j = PAIR
        sine = plan.interactions(g, [i, j])[1][[0, 1], [j, i]]
        if not torch.equal(sine == 0, far[0, [i, j], [j, i]]):
            raise ValueError("projected sine response disagrees with the KH prediction")
    return gain, far


def slopes(problem, point, parts):
    x = torch.tensor(point, dtype=torch.float64, requires_grad=True)
    _, solution = problem.evaluate(x, problem.mesh(4, parts))
    az, el = problem.direction
    gains = solution.gain(azimuth_deg=az, elevation_deg=el)
    return [torch.autograd.grad(g, x, retain_graph=True)[0].tolist() for g in gains]


def measurements():
    problem = next(p for p in PROBLEMS if p.name == "doublet")
    path = dict(training())[problem.name]
    (point,) = (t.values for t in path if t.selected)
    for parts in (1, 4):
        bands = zip(frequencies(problem.name), slopes(problem, point, parts), strict=True)
        for mhz, grad in bands:
            for axis, name in enumerate(problem.variables):
                steps_um = (200, 130, 125, 120, 100)
                if name == "guide_x":
                    steps_um = (400, *steps_um)
                probes = [(0.0, um / 1e6) for um in steps_um]
                if mhz == HIGH:
                    probes.extend((crossing(point, axis), h) for h in (1e-8, 2e-8))
                for center, h in probes:
                    lo, left = probe(point, axis, center - h, parts, mhz)
                    hi, right = probe(point, axis, center + h, parts, mhz)
                    direct, image = left != right
                    crossed = mhz == HIGH and center - h < crossing(point, axis) <= center + h
                    expected = [list(PAIR), list(PAIR[::-1])] if crossed else []
                    if direct.nonzero().tolist() != expected or image.any():
                        raise ValueError("KH crossings disagree with the pair prediction")
                    yield (
                        parts,
                        name,
                        mhz,
                        center,
                        h,
                        direct.sum().item(),
                        image.sum().item(),
                        lo,
                        hi,
                        grad[axis] if center == 0 else "",
                        (hi - lo) / (2 * h) if center == 0 else "",
                        hi - lo - 2 * h * grad[axis] if center == 0 else "",
                    )


def main():
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        (
            "drive_parts variable MHz center_offset_m h_m kh_direct kh_image "
            "gain_minus gain_plus autograd_per_m fd_per_m excess_gain"
        ).split()
    )
    for row in measurements():
        out.writerow([f"{v:.16g}" if isinstance(v, float) else v for v in row])


if __name__ == "__main__":
    main()
