"""Hold the metal, annulus and source fixed in a meridian Maxwell calculation."""

import csv
from argparse import ArgumentParser
from math import pi
from pathlib import Path

import numpy as np
import torch

from antsolve import DefaultSolver
from antsolve.solvers._conventions import ETA, K_PER_HZ
from antsolve.solvers.axial import Jacket, VoltageSpan, _meridian
from antsolve.solvers.axial._solve import DipoleSolution, _section

from .check import ALTERNATE, REFERENCE
from .regions import regions

HERE = Path(__file__).parent
CASES = {
    # Length (m), span (m), frequency (Hz), metal and jacket radii (m).
    "long": (20.0, 0.040, 7.1e6, 0.001, 0.0015),
    "short": (0.500, 0.002, 285e6, 0.001, 0.0015),
    "wide": (0.2032, 0.002, 0.422578 * 299.8e6 / 0.2032, 0.000315, 0.00185),
}
EPS = {"bare": None, "transparent": 1.0, "lossless": 2.3, "lossy": 2.3 - 0.01j}
LIMIT = 2200 << 20
GRIDS = {
    "long": {
        "public": 1,
        "cubic": _meridian._Rule(3, 0.010, 2.1, 18, 15),
        "edge": _meridian._Rule(3, 0.006, 1.8, 24, 18),
        "quartic": _meridian._Rule(4, 0.015, 2.1, 18, 14),
        "outer": _meridian._Rule(4, 0.015, 2.1, 18, 18, 1.30),
    },
    "short": {"public": 1, "middle": 2, "fine": 3},
    "wide": {"public": 1, "middle": 2, "fine": 3},
}


def stationary(field, epsilon):
    """Recover the port admittance from a stationary, unconjugated reaction.

    For the meridian load f, 2 fᵀq / factor is the ordinary current. At
    the exact discrete solution A q = f, (2 fᵀq - qᵀAq) is stationary.
    Before stiffness products subtract the local constant separately
    along each derivative axis. This avoids cancelling very large terms
    on long thin cells. The axis trace already vanishes.
    """
    g, k, p = field.section, field.k, field.degree
    r, z = field.r, field.z
    re, ze, _, cells = _meridian._connect(g, r, z, p)
    kr, mr = _meridian._line(re, p, field.air_r, True)
    kz, mz = _meridian._line(ze, p, field.air_z, False)
    q = field.q.numpy().ravel()[cells].reshape(*cells.shape[:2], p + 1, p + 1)

    def reaction(v, radial, axial):
        applied = radial[:, None] @ v @ axial.swapaxes(-1, -2)
        return (v * applied).sum(axis=(-2, -1))

    stiffness = reaction(q - q[:, :, :1], kr, mz) + reaction(q - q[:, :, :, :1], mr, kz)
    if g.outer:
        material = (re[:-1] >= g.inner) & (re[1:] <= g.outer)
        covered = (ze[:-1] >= g.start) & (ze[1:] <= g.end)
        stiffness[np.ix_(material, covered)] /= epsilon
    form = (stiffness - k**2 * reaction(q, mr, mz)).sum()
    return 2 * field.current.item() - 2 * form / (2j * pi * k / ETA)


def solution(name, grid, case):
    length, span, hz, radius, outer = CASES[name]
    eps = EPS[case]
    feed = VoltageSpan(span)
    coat = None if eps is None else Jacket(outer, eps)
    rule = GRIDS[name][grid]
    if isinstance(rule, int):
        return DefaultSolver().solve_dipole(
            length=length,
            radius=radius,
            frequency_hz=hz,
            feed=feed,
            jacket=coat,
            level=rule,
            limit_bytes=LIMIT,
        )

    section, material = _section(length, radius, feed, coat)
    field = _meridian._solve(section, K_PER_HZ * hz, material, rule, LIMIT, None)
    return DipoleSolution(torch.ones((), dtype=torch.complex128), field)


def evaluate(name, grid, case, ans):
    field = ans._unit
    z = ans.impedance.item()
    stable = 1 / stationary(field, EPS[case])
    far = ans.far_field([[1, 0, 0]])[0, 2].item()
    accepted = ans.accepted_power.item()
    heat = ans.absorbed_power().item()
    radiation = ans.radiated_power().item()
    print(
        name,
        grid,
        case,
        f"Z {z:.7f}, stationary {stable:.7f}, "
        f"heat {heat * 1e6:.7f} µW, residual {field.residual:.2g}",
        flush=True,
    )
    return dict(
        grid=grid,
        case=case,
        nr=len(field.r),
        nz=len(field.z),
        residual=field.residual,
        R=z.real,
        X=z.imag,
        stationary_R=stable.real,
        stationary_X=stable.imag,
        accepted_W=accepted,
        heat_W=heat,
        radiated_W=radiation,
        Fz_re=far.real,
        Fz_im=far.imag,
    )


def generate(name, path):
    path.mkdir(exist_ok=True, parents=True)
    strips = []
    with (path / f"{name}.csv").open("w", newline="") as stream:
        out = None
        for grid in GRIDS[name]:
            for case in EPS:
                ans = solution(name, grid, case)
                row = evaluate(name, grid, case, ans)
                if out is None:
                    out = csv.DictWriter(stream, fieldnames=row.keys(), lineterminator="\n")
                    out.writeheader()
                out.writerow(row)
                stream.flush()
                if case == "transparent":
                    air = ans._unit
                if case == "lossy" and grid in (REFERENCE[name], ALTERNATE[name]):
                    strips.extend(regions(name, grid, air, ans._unit, EPS[case]))
    with (path / f"{name}_regions.csv").open("w", newline="") as stream:
        out = csv.DictWriter(stream, fieldnames=strips[0].keys(), lineterminator="\n")
        out.writeheader()
        out.writerows(strips)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("name", choices=CASES, nargs="+")
    parser.add_argument("--out", type=Path, default=HERE)
    args = parser.parse_args()
    torch.set_num_threads(1)
    for name in args.name:
        generate(name, args.out)
