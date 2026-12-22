"""Capture all comparison cases before inspecting the independent reference."""

from csv import DictWriter
from math import tau
from pathlib import Path
import sys

import torch

from antsolve.solvers.coated._section import RoundConductor, solve

FREQUENCY = 1e7
_FIVE = (0.5, 1.0, 2.3 - 0.04j)
_EIGHT = (0.8, 1.3, 4 - 0.16j)
CASES = {
    "bare": ((0.5, 0.5, 1), (0.8, 0.8, 1), 3.0),
    "equal": ((0.5, 1.0, 2.3), (0.5, 1.0, 2.3), 2.2),
    "one": ((0.6, 1.1, 3.1 - 0.08j), (0.8, 0.8, 1), 2.8),
    "unequal": (_FIVE, _EIGHT, 2.4),
    "far": (_FIVE, _EIGHT, 5.0),
    "close": ((0.5, 1.0, 12 - 0.3j), (0.8, 1.3, 2.3 - 0.04j), 2.32),
}


def _conductor(data):
    a, b, e = data
    if a == b:
        return RoundConductor(a * 1e-3), None
    real = torch.tensor(e.real, dtype=torch.float64, requires_grad=True)
    return RoundConductor(a * 1e-3, b * 1e-3, real + 1j * e.imag), real


def _pair(key, z):
    return {key + "_re": z.real, key + "_im": z.imag}


def evaluate(case, order):
    first, second, spacing = CASES[case]
    d = torch.tensor(spacing * 1e-3, dtype=torch.float64, requires_grad=True)
    a, e1 = _conductor(first)
    b, _ = _conductor(second)
    line = solve(a, b, spacing=d, frequency_hz=FREQUENCY, order=order)
    inputs = (d,) if e1 is None else (d, e1)
    c = line.capacitance
    real = torch.autograd.grad(c.real, inputs, retain_graph=True)
    imag = torch.autograd.grad(c.imag, inputs)
    slopes = [complex(x.item(), y.item()) for x, y in zip(real, imag, strict=True)]
    material = 0j if e1 is None else slopes[1]
    theory = line.capacitance_sensitivity[0].item()
    heat = line.jacket_heat(2).tolist()
    conductance = line.conductance.item()
    terminal = -tau * FREQUENCY * c.imag.item()
    return dict(
        case=case,
        **_pair("C", c.item()),
        G=conductance,
        **_pair("Z0", line.characteristic_impedance.item()),
        **_pair("gamma", line.propagation_constant.item()),
        H1=heat[0],
        H2=heat[1],
        **_pair("dD", slopes[0]),
        **_pair("deps1", material),
        order=line.order,
        change=line.relative_change,
        residual=line.relative_residual,
        material_error=abs(material - theory) / max(abs(theory), 1e-30),
        loss_error=abs(terminal - conductance) / max(abs(terminal), 1e-30),
    )


def study(out):
    out.mkdir(parents=True, exist_ok=True)
    with (
        (out / "results.csv").open("w", newline="") as record,
        (out / "refinement.csv").open("w", newline="") as history,
    ):
        columns = (
            "case C_re C_im G Z0_re Z0_im gamma_re gamma_im H1 H2 dD_re dD_im "
            "deps1_re deps1_im order change residual material_error loss_error"
        ).split()
        values = DictWriter(record, columns, lineterminator="\n")
        trace = DictWriter(history, [*columns, "error"], lineterminator="\n")
        values.writeheader()
        trace.writeheader()
        for case in CASES:
            best = None
            for order in (64, 128, 256, 512):
                try:
                    row = evaluate(case, order)
                except ArithmeticError as error:
                    trace.writerow(dict(case=case, order=order, error=str(error)))
                    print(case, "rejected", error, flush=True)
                else:
                    if best is None:
                        best = row
                        values.writerow(row)
                    trace.writerow(row)
                    print(case, row["order"], "change", row["change"], flush=True)
                history.flush()
                if case == "bare" or (order >= 256 and best and best["order"] < order):
                    break
            if best is None:
                raise ArithmeticError(f"no converged order for {case}")


if __name__ == "__main__":
    study(Path(sys.argv[1]))
