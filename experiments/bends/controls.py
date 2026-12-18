"""Test the mixed sheet on a straight cylinder, two cylinders and a toroidal ring."""

import argparse
from pathlib import Path

import numpy as np

from . import fields, geometry
from .surface import integrate, solve
from .tables import read, save, impedance

HERE = Path(__file__).parent
SPECTRA = HERE.parent / "galerkin" / "evidence"


def rings(threads, reference_dir):
    reference = {
        (float(r["radius_m"]), int(r["m_max"])): r
        for r in read(reference_dir, "loop")
        if r["study"] == "basis"
    }
    for radius in (0.002, 0.005, 0.010):
        for n, order in ((8, 8), (12, 12), (16, 16)):
            pairs = integrate(geometry.ring(radius, n), 6, order=order, threads=threads)
            for m in (0, 1, 2, 3, 4, 6):
                sol = solve(pairs, m)
                target = reference[radius, m]
                out, _ = fields.measure(sol, phi90=0)
                c, ends = fields.turn(sol)
                # A uniform drive on a full ring gives no s dependence and no hoop current.
                i = np.zeros(3, complex)
                i[: min(3, m + 1)] = c[[0, 1, 3][: m + 1]]
                expected = np.array(
                    [
                        complex(float(target[f"i{j}_real_a"]), float(target[f"i{j}_imag_a"]))
                        for j in range(3)
                    ]
                )
                error = abs(i - expected).max() / abs(expected[0])
                e = complex(out["phi90_real_v"], out["phi90_imag_v"])
                e_ref = complex(float(target["e90_real_v"]), float(target["e90_imag_v"]))
                yield dict(
                    radius_mm=1000 * radius,
                    panels=n,
                    order=order,
                    m=m,
                    **out,
                    dz_ohm=abs(sol.z - impedance(target)),
                    de_rel=abs(e / e_ref - 1),
                    di_rel=error,
                    inner_abs_a=abs(ends[0]),
                    outer_abs_a=abs(ends[1]),
                    max_hoop_a=sol.tube.a * abs(sol.hoop).max(),
                    variation_a=abs(sol.axial - sol.axial[0, 0]).max(),
                    max_bubble_a=abs(sol.bubble).max(),
                    residual=sol.residual,
                )


def straight(threads):
    previous = read(SPECTRA, "graded")
    for pair in (False, True):
        reference = read(SPECTRA, "pair_reference" if pair else "reference")
        target = next(
            r
            for r in reference
            if r["study"] == "reference"
            and r["modes"] == "1024"
            and int(r["frequency_hz"]) == geometry.F0
        )
        sets = (
            [(20, 2, 2), (40, 4, 2), (64, 6, 2), (96, 9, 2), (128, 12, 1)]
            if pair
            else [(24, 3, 1), (64, 6, 1), (128, 12, 1)]
        )
        for n, parts, mmax in sets:
            old = next(
                r
                for r in previous
                if r["case"] == ("pair" if pair else "graded")
                and int(r["hz"]) == geometry.F0
                and r["move"] == "tips"
                and r["method"] == "tube"
                and int(r["parts"]) == parts
                and int(r["count"]) == n
            )
            pairs = integrate(geometry.straight(n, parts, pair=pair), mmax, threads=threads)
            for degree, m in [(1, 0)] + [(2, j) for j in range(mmax + 1)]:
                sol = solve(pairs, m, quadratic=degree == 2)
                out, _ = fields.measure(sol, phi90=np.pi / 2 if pair else 0)
                yield dict(
                    case="pair" if pair else "dipole",
                    count=n,
                    parts=parts,
                    degree=degree,
                    m=m,
                    unknowns=sol.unknowns,
                    **out,
                    ref_r_ohm=impedance(target).real,
                    ref_x_ohm=impedance(target).imag,
                    dz_axis_ohm=abs(sol.z - impedance(target)),
                    dz_pwl_ohm=abs(sol.z - impedance(old)),
                    max_higher_mode_a=abs(sol.axial[..., 1:]).max(initial=0.0),
                    max_hoop_a=sol.tube.a * abs(sol.hoop).max(),
                    residual=sol.residual,
                )
            del pairs


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument("--threads", type=int, default=1)
    args = p.parse_args()
    reference_dir = args.out if (args.out / "loop.csv").is_file() else HERE / "evidence"
    save(args.out, "torus", list(rings(args.threads, reference_dir)))
    save(args.out, "straight", list(straight(args.threads)))


if __name__ == "__main__":
    main()
