"""Reconstruct Mike Markowski's 40 m band dipole sweep (AB3AP) at zenith.

Published NEC-81 numerical checkpoints and problem definition:
https://udel.edu/~mm/nec5/dipoleHgtSweep.html
The site's separate NEC-5 column uses a different basis and is not a parity test.
"""

import argparse
import csv
from dataclasses import replace

import numpy as np

from ..tensor.wire import C0, ETA, Plan
from .engine import prepare
from .models import RESULTS, ROOT, Model, Wire

BASE = ROOT / "benchmarks/heights"

# Height in wavelengths, R, X and zenith dBi at GN 0 and GN 2.
CHECKS = (
    (0.02, 31.7, 129.5, -0.14, 72.4, -9.2, -4.24),
    (0.05, 35.3, -11.1, 2.26, 52.7, -19.1, 0.46),
    (0.10, 43.0, -12.5, 5.13, 50.2, -15.2, 4.45),
    (0.15, 56.4, -7.7, 6.09, 59.0, -10.2, 5.89),
    (0.25, 79.6, -16.1, 5.78, 79.3, -17.1, 5.79),
    (0.35, 82.3, -34.9, 3.27, 81.9, -35.0, 3.30),
    (0.50, 63.3, -41.2, -5.89, 69.0, -43.4, -6.27),
)


def create(height, n=21):
    return Model(
        (Wire(1, n, (-10.0, 0.0, height), (10.0, 0.0, height), 0.001),),
        ((1, n // 2 + 1, 1.0),),
        7.15,
        0,
    )


def reference(m):
    import PyNEC

    c = prepare(PyNEC, m)
    c.rp_card(0, 1, 1, 0, 0, 0, 0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    return (
        c.get_input_parameters(0).get_impedance()[0],
        c.get_radiation_pattern(0).get_gain()[0, 0],
    )


def independent(m, spectral=False):
    observer = Plan(replace(m, ground=0))
    p = observer if not spectral else Plan(replace(m, ground=-1), kh=None)
    g = p.geometry()
    basis = p.basis(g)
    matrix = p.assemble(g, basis)
    if spectral:
        from ..tensor.halfspace import reflected

        matrix += reflected(p, g, order=32, source_nodes=20, tail=55)
    coeff = np.linalg.solve(matrix, p.rhs(g))
    abc = p.currents(g, basis, coeff)
    feed = (abc[0] + abc[2])[p.feeds[0]]
    et, ep = observer.field(g, abc, np.zeros(1), np.zeros(1))
    gain = 4 * np.pi * (abs(et) ** 2 + abs(ep) ** 2) / (ETA * feed.real)
    return 1 / feed, 10 * np.log10(gain[0])


def study():
    for height, *numbers in CHECKS:
        h = height * C0 / 7.15e6
        for n in (21, 41, 81):
            m = create(h, n)
            for gn in (0, 2):
                job = replace(m, ground=gn)
                z, g = reference(job)
                zp, gp = independent(job, gn == 2)
                zr, gr = reference(replace(create(round(h, 1), n), ground=gn))
                i = 0 if gn == 0 else 3
                target = complex(*numbers[i : i + 2])
                angle = numbers[i + 2]
                yield dict(
                    height_wavelengths=height,
                    height_m=h,
                    n=n,
                    gn=gn,
                    pynec_R=z.real,
                    pynec_X=z.imag,
                    pynec_zenith_dbi=g,
                    study_R=zp.real,
                    study_X=zp.imag,
                    study_zenith_dbi=gp,
                    pynec_vs_study_ohm=abs(z - zp),
                    pynec_vs_study_db=abs(g - gp),
                    height_rounding_ohm=abs(zr - z),
                    height_rounding_db=abs(gr - g),
                    external_delta_ohm=abs(z - target) if n == 21 else "",
                    external_delta_db=abs(g - angle) if n == 21 else "",
                    study_vs_external_ohm=abs(zp - target) if n == 21 else "",
                    study_vs_external_db=abs(gp - angle) if n == 21 else "",
                )


def cases():
    for height, *_ in CHECKS:
        for gn in (0, 2):
            job = replace(create(height * C0 / 7.15e6), ground=gn)
            name = f"hf_{round(height * 100):02d}_g{gn}"
            yield name, job


def generate():
    for style in ("free", "fixed"):
        target = BASE / style
        target.mkdir(parents=True, exist_ok=True)
        for name, job in cases():
            (target / (name + ".nec")).write_text(job.deck(name, style))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--decks", action="store_true")
    generate()
    if not parser.parse_args().decks:
        rows = list(study())
        with (RESULTS / "height_sweep.csv").open("w") as f:
            w = csv.DictWriter(f, rows[0])
            w.writeheader()
            w.writerows(rows)
