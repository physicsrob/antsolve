"""Write the plane wave comparison to stdout as CSV."""

import argparse
import csv
from itertools import chain
import sys

from ..volume.vie import Cube
from .cartesian import volume
from .radial import K, EPS, RADII, sphere

MATERIAL = {"clear": EPS, "loss": (2, 4 - 0.2j, 6)}
RULES = ("tensor", "snap", "arithmetic", "scalar")


def row(rule, n, case, mhz, value, ref):
    def pct(a, b):
        return 100 * abs(a / b - 1)

    return dict(
        mhz=mhz,
        material=case,
        method=rule,
        n=n,
        q_ext=value.ext,
        q_scat=value.scatter,
        q_abs=value.absorb,
        balance=abs(value.ext - value.absorb - value.scatter) / abs(value.ext),
        f_re_m=value.far.real,
        f_im_m=value.far.imag,
        df_re=value.slope.real,
        df_im=value.slope.imag,
        scatter_err_pct=pct(value.scatter, ref.scatter),
        absorb_err_pct=pct(value.absorb, ref.absorb) if case == "loss" else "",
        far_err_pct=pct(value.far, ref.far),
        slope_err_pct=pct(value.slope, ref.slope),
    )


def results(mhz, grids, cases, selected, *, tight=False):
    k = K * mhz / 900
    refs = {case: sphere(k=k, eps=MATERIAL[case]) for case in cases}
    for case, ref in refs.items():
        yield row("waves", 0, case, mhz, ref, ref)
    for n in grids:
        cube = Cube(n, 2 * RADII[-1], k, order=10 if tight else 8)
        for case, ref in refs.items():
            for rule in selected if case == "clear" else ("tensor",):
                options = dict(rtol=1e-12, angles=16) if tight else {}
                value = volume(cube, rule, eps=MATERIAL[case], **options)
                yield row(rule, n, case, mhz, value, ref)
        del cube


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--grids", nargs="+", type=int, default=[12, 16, 24])
    p.add_argument("--mhz", type=int, default=900)
    p.add_argument("--tight", action="store_true")
    p.add_argument("--cases", nargs="+", choices=tuple(MATERIAL), default=list(MATERIAL))
    p.add_argument("--rules", nargs="+", choices=RULES, default=RULES)
    args = p.parse_args()
    generated = results(args.mhz, args.grids, args.cases, args.rules, tight=args.tight)
    first = next(generated)
    writer = csv.DictWriter(sys.stdout, first.keys(), lineterminator="\n")
    writer.writeheader()
    for result in chain([first], generated):
        writer.writerow(result)
        sys.stdout.flush()
