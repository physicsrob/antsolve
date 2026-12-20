"""Test where one interior constraint fails and how a nearby mode affects slopes."""

from argparse import ArgumentParser
from csv import DictWriter
from pathlib import Path

import numpy as np
from .sphere import Problem, locate, mie, observe, solution


def second():
    """A different excited cavity mode, invisible to the center electric test."""
    for n in (2, 3):
        p, width = locate(n, polarization="H")
        for weight in (0, 1, "center_H", "combined"):
            row = observe(p, weight, order=14, check=True)
            u = solution(p, weight)[0]
            h = np.linalg.norm(p.center_h @ u - [0, 1, 0])
            yield dict(triangles=20 * n * n, ka=p.body.k, width=width, center_etaH=h, **row)


def slopes():
    """Differentiate a complex *field*, with no absolute value before differencing."""
    x = 2.744
    for n in (3, 4):
        for step in (2.0e-5, 1.0e-5, 5.0e-6):
            ref = (mie(x + step)[2] - mie(x - step)[2]) / (2 * step)
            probes = [Problem.build(x + sign * step, n) for sign in (1, -1)]
            for weight in (0, 1):
                values = []
                for p in probes:
                    u = solution(p, weight)[0]
                    f = p.body.far(np.r_[u, np.zeros_like(u)], np.array([[0.0, 0.0, -1.0]]))
                    values.append(f[0, 0])
                actual = (values[0] - values[1]) / (2 * step)
                yield dict(
                    triangles=20 * n * n,
                    ka=x,
                    step=step,
                    method="center" if weight else "electric",
                    real=actual.real,
                    imag=actual.imag,
                    exact_re=ref.real,
                    exact_im=ref.imag,
                    relative_error=abs(actual / ref - 1),
                )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    for label, task in (("second", second), ("slopes", slopes)):
        rows = list(task())
        for r in rows:
            keys = (
                ("center_etaH", "probe_E", "back_error")
                if label == "second"
                else ("relative_error",)
            )
            print(label, r["triangles"], r["method"], *(r[k] for k in keys), flush=True)
        if args.write:
            with Path(__file__).with_name(label + ".csv").open("w", newline="") as f:
                writer = DictWriter(f, rows[0].keys(), lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)
