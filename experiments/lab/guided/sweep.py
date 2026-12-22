"""Vary electrical spacing and geometry at the public line solver's actual inputs."""

from pathlib import Path
import sys

from antsolve import DefaultSolver
from antsolve.solvers.coated import RoundConductor
from antsolve.solvers._conventions import K_PER_HZ

from ..delta.check import write
from .limit import long_wave
from .predict import MATERIALS, Pair, branch


def cases():
    for case, eps in MATERIALS.items():
        for k in (1e-5, 1e-4, 1e-3, 0.01, 0.05, 0.10, 0.14):
            yield case, 1.0, Pair(eps, k)
        # Vary only D, keeping the same physical cores, jackets and frequency.
        for d in (0.625, 0.80, 1.0, 1.50, 2.50, 5.0, 10.0):
            yield case, d, Pair(eps, 0.012 * d, (0.12 / d,) * 2, (0.24 / d,) * 2)


def results():
    solver = DefaultSolver()
    for case, d, pair in cases():
        first, second = [
            RoundConductor(a * d, b * d, e)
            for a, b, e in zip(pair.core, pair.outside, pair.materials, strict=True)
        ]
        k = pair.frequency / d
        transverse = solver.line_parameters(first, second, spacing=d, frequency_hz=k / K_PER_HZ)
        qt = transverse.propagation_constant.item() / (1j * k)
        pc, pm, rm = long_wave(pair)
        p1, r1, _ = branch(pair, qt, 12)
        p, r, res = branch(pair, p1, 20)
        if not (r.real < 0 and abs(pc - qt) < 2e-9 and abs(p - p1) < 1e-7 and abs(r - r1) < 1e-6):
            raise ArithmeticError((case, d, pair.frequency, qt, pc, p, r, p1, r1))
        yield dict(
            case=case,
            D=d,
            kD=pair.frequency,
            quasi=qt.real,
            quasi_loss=-qt.imag,
            static_check=abs(pc - qt),
            matched=pm.real,
            matched_loss=-pm.imag,
            matched_ratio_re=rm.real,
            matched_ratio_im=rm.imag,
            wave=p.real,
            wave_loss=-p.imag,
            ratio_re=r.real,
            ratio_im=r.imag,
            imbalance=abs((1 + r) / (1 - r)),
            phase_pct=100 * (p.real / qt.real - 1),
            loss_pct=100 * (p.imag / qt.imag - 1) if qt.imag else "",
            p_step=abs(p1 - p),
            ratio_step=abs(r1 - r),
            residual=res,
        )


if __name__ == "__main__":
    rows = list(results())
    write(Path(sys.argv[1]), rows)
    for row in rows:
        if row["case"] == "unequal":
            print(
                *(f"{row[k]:.6g}" for k in ("D", "kD", "quasi", "wave", "phase_pct", "imbalance"))
            )
