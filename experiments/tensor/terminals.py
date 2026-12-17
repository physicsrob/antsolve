"""Numerical experiment for ideal voltage terminals and reciprocal two-ports."""

from dataclasses import dataclass

import numpy as np

from .wire import Plan


def line_admittance(z0, length_waves, shunt1=0j, shunt2=0j):
    """Lossless line, in siemens. Negative Z0 denotes a crossed connection."""
    phase = 2 * np.pi * length_waves
    if not np.isfinite([z0, phase, shunt1, shunt2]).all() or z0 == 0 or phase <= 0:
        raise ValueError("Invalid transmission line")
    if abs(np.sin(phase)) < 1e-10:
        raise ArithmeticError("Half-wave multiple requires a voltage constraint")
    y12 = 1j / (np.sin(phase) * z0)
    y11 = -1j / (np.tan(phase) * abs(z0))
    return np.array([[y11 + shunt1, y12], [y12, y11 + shunt2]])


@dataclass
class Solution:
    voltage: np.ndarray
    source_current: np.ndarray
    abc: tuple
    input_power: float
    antenna_power: float
    circuit_power: float
    kcl_error: float
    condition: float


class Terminals:
    """Unit-drive solutions at distinct 0-based wire segments.

    The first n terminals have prescribed voltages. Every remaining terminal
    is a floating circuit connection, with zero net externally supplied current.
    """

    def __init__(self, model, indices):
        self.segments = s = np.asarray(indices)
        if (
            s.ndim != 1
            or not len(s)
            or s.dtype.kind not in "iu"
            or len(np.unique(s)) != len(s)
            or min(s) < 0
            or max(s) >= model.n
        ):
            raise ValueError("Expected distinct valid absolute segment indices")
        self.plan = p = Plan(model)
        self.geometry = g = p.geometry()
        basis = p.basis(g)
        matrix = p.assemble(g, basis, "legacy", tile=64)
        unit = np.zeros((len(s), p.n), complex)
        unit[np.arange(len(s)), s] = 1
        # Solve every excitation column with the same factorization.
        self.coefficients = np.linalg.solve(matrix, p.rhs(g, unit).T)
        self.current_columns = p.currents(g, basis, self.coefficients.T)
        a, _, c = self.current_columns
        self.admittance = (a + c).T[s]

    def solve(self, drive, circuit):
        drive = np.asarray(drive, complex)
        y = np.asarray(circuit, complex)
        if (
            drive.ndim != 1
            or not 1 <= drive.size <= len(self.segments)
            or y.shape != self.admittance.shape
        ):
            raise ValueError("Invalid terminal excitation or admittance shape")
        if not np.isfinite(y).all() or not np.isfinite(drive).all():
            raise ValueError("Non-finite circuit")
        total = self.admittance + y
        n = len(drive)
        v = np.zeros(len(self.segments), complex)
        v[:n] = drive
        cond = 1.0
        if n < len(v):
            block = total[n:, n:]
            cond = float(np.linalg.cond(block))
            scale = max(np.linalg.norm(self.admittance[n:, n:]), np.linalg.norm(y[n:, n:]), 1e-30)
            if not np.isfinite(cond) or cond > 1e12 or np.linalg.norm(block) < 1e-12 * scale:
                raise ArithmeticError("Poorly conditioned floating terminals")
            v[n:] = np.linalg.solve(block, -total[n:, :n] @ drive)
        injected = total @ v
        abc = tuple(v @ component for component in self.current_columns)
        return Solution(
            voltage=v,
            source_current=injected[:n],
            abc=abc,
            input_power=np.vdot(drive, injected[:n]).real / 2,
            antenna_power=np.vdot(v, self.admittance @ v).real / 2,
            circuit_power=np.vdot(v, y @ v).real / 2,
            kcl_error=np.linalg.norm(injected[n:]) / max(np.linalg.norm(injected[:n]), 1e-30),
            condition=cond,
        )
