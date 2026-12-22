"""Reproduce the finite jacket radiation and power comparisons."""

import argparse
import csv
from dataclasses import replace
from pathlib import Path

import numpy as np
import torch
from torch.autograd import forward_ad

from antsolve.solvers.axial import _meridian, _radiation
from antsolve.solvers.axial._types import Section
from antsolve.solvers.joint.types import K_PER_HZ

from .independent import Direct

SPAN = Section(0.2032, 0.000315, 0.002)
COAT = replace(SPAN, inner=SPAN.radius, outer=0.00185, end=SPAN.length / 2)
GAP = Section(0.5, 0.001, 0.002, 0.0005)
COLLAR = replace(GAP, inner=0.00105, outer=0.0015, end=0.002)
CASES = {
    "span": (SPAN, 1.0),
    "flush": (COAT, 2.3),
    "lossy": (COAT, 2.3 - 0.1j),
    "gap": (GAP, 1.0),
    "collar": (COLLAR, 2 - 0.1j),
}
MU = np.array([0.0, 0.4, 0.8])
SINE = np.sqrt(1 - MU**2)
VIEW = np.stack((SINE, np.zeros_like(MU), MU), axis=1)
THETA = torch.from_numpy(np.stack((MU, np.zeros_like(MU), -SINE), axis=1))


def save(name, rows):
    path = Path(__file__).with_name(name + ".csv")
    with path.open("w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def observe(g, eps, level):
    frequency = 285e6 if g.source_radius is not None else 0.435 * 299.8e6 / g.length
    f = _meridian.solve(g, K_PER_HZ * frequency, eps, level, 4 << 30)
    far = (_radiation.far(f, VIEW) * THETA).sum(1)
    return f, far, _radiation.radiated(f)


def values(level):
    powers, fields = [], []
    for name, (g, eps) in CASES.items():
        f, far, p = observe(g, torch.tensor(eps, dtype=torch.complex128), level)
        direct = Direct(f)
        pec, feed, polarization = direct.currents(MU, eps)
        powers.append(
            dict(
                case=name,
                input=f.current.item().real / 2,
                heat=f.heat.item(),
                p16=p.item(),
                p32=_radiation.radiated(f, 32).item(),
                **{f"cylinder_{i}": direct.cylinder(i / 100) for i in (32, 53, 71)},
            )
        )
        for j, mu in enumerate(MU):
            row = dict(case=name, mu=mu)
            for label, vec in (
                ("far", far.numpy()),
                ("pec", pec),
                ("feed", feed),
                ("bound", polarization),
            ):
                row[label + "_re"] = vec[j].real
                row[label + "_im"] = vec[j].imag
            fields.append(row)
        print("Solved", name, "level", level, "grid", tuple(f.q.shape), flush=True)
    save(f"power{level}", powers)
    save(f"field{level}", fields)


def slopes():
    rows = []
    for name in ("air", "lossy", "collar"):
        g, eps = CASES[name] if name != "air" else (COAT, 1.0)
        e = torch.tensor(eps, dtype=torch.complex128)
        with forward_ad.dual_level():
            x = forward_ad.make_dual(e, torch.ones_like(e))
            _, far, power = observe(g, x, 1)
            df = forward_ad.unpack_dual(far).tangent.numpy()
            dp = forward_ad.unpack_dual(power).tangent.item()
        step = 1e-3
        _, hi, phi = observe(g, e + step, 1)
        _, lo, plo = observe(g, e - step, 1)
        fd = (hi - lo).numpy() / (2 * step)
        pd = (phi - plo).item() / (2 * step)
        for mu, a, b in zip(MU, df, fd, strict=True):
            rows.append(
                dict(
                    case=name,
                    mu=mu,
                    ad_re=a.real,
                    ad_im=a.imag,
                    fd_re=b.real,
                    fd_im=b.imag,
                    ad_W=dp,
                    fd_W=pd,
                )
            )
        print("Differentiated", name, flush=True)
    save("slopes", rows)


def matched():
    """Keep the collar mesh and projection cylinder when replacing material by air."""
    rows = []
    for level in (1, 2, 3):
        _, far, _ = observe(COLLAR, torch.tensor(1.0, dtype=torch.complex128), level)
        for mu, value in zip(MU, far.numpy(), strict=True):
            rows.append(dict(case=str(level), mu=mu, far_re=value.real, far_im=value.imag))
    save("matched", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("studies", nargs="+", choices=("1", "2", "3", "slopes", "matched"))
    for study in parser.parse_args().studies:
        if study == "slopes":
            slopes()
        elif study == "matched":
            matched()
        else:
            values(int(study))
