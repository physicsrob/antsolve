"""Reusable PyTorch responses of a fixed wire operator at one frequency."""

from dataclasses import dataclass

import torch

from .wire import ETA, K


@dataclass
class Solution:
    voltage: torch.Tensor
    source_current: torch.Tensor
    wire_current: torch.Tensor
    power: torch.Tensor
    circuit_loss: torch.Tensor
    kcl_error: torch.Tensor

    @property
    def impedance(self):
        return self.voltage[..., : self.source_current.shape[-1]] / self.source_current


@dataclass
class Observation:
    theta: torch.Tensor
    phi: torch.Tensor

    def __call__(self, solution):
        if not torch.all(solution.power > 0):
            raise ValueError("Nonpositive accepted power")
        et = solution.voltage @ self.theta
        ep = solution.voltage @ self.phi
        relative = K * (et.abs().square() + ep.abs().square()) / (ETA * solution.power[..., None])
        return et, ep, 10 * torch.log10(relative.clamp_min(1e-120))


class Responses:
    """Prepared unit drives and independent field projections on one wire model.

    Indices are zero-based physical segment numbers. The first D have
    prescribed voltages. The remaining nodes are floating network terminals.
    """

    def __init__(self, plan, segments=None, *, geometry=None, order="legacy"):
        if plan.alg.xp is not torch:
            raise TypeError("A PyTorch plan is required")
        self.plan = p = plan
        self.g = g = p.geometry() if geometry is None else geometry
        if g.center.ndim != 2:
            raise ValueError("Prepare one geometry and frequency")
        self.segments = s = tuple(p.feeds if segments is None else segments)
        if not s or len(set(s)) != len(s) or not all(type(i) is int and 0 <= i < p.n for i in s):
            raise ValueError("Expected distinct absolute segment indices")
        basis = p.basis(g)
        matrix = p.assemble(g, basis, order, tile=64)
        units = (p.alg.arr(s, "int64")[:, None] == p.idx).to(torch.complex128)
        # Multiple right hand sides in one solve. The result carries the
        # factorization's backward rule if the geometry requires gradients.
        weights = torch.linalg.solve(matrix, p.rhs(g, units).T).T
        self.columns = p.currents(g, basis, weights)
        self.current = self.columns[0] + self.columns[2]
        self.y = self.current[:, list(s)].T

    def observe(self, theta, phi):
        theta, phi = map(self.plan.alg.arr, (theta, phi))
        if theta.ndim != 1 or theta.shape != phi.shape:
            raise ValueError("Expected paired one-dimensional directions in radians")
        return Observation(*self.plan.field(self.g, self.columns, theta, phi))

    def solve(self, voltage, network=None):
        """The last axis is the port index. Leading axes are control sweeps."""

        def as_complex(x):
            return self.plan.alg.arr(x, "complex128")

        v = as_complex(voltage)
        k = len(self.segments)
        if not v.ndim or not 0 < (d := v.shape[-1]) <= k:
            raise ValueError("Invalid drive shape")
        circuit = torch.zeros_like(self.y) if network is None else as_complex(network)
        if circuit.shape[-2:] != (k, k) or not (
            torch.isfinite(v).all() and torch.isfinite(circuit).all()
        ):
            raise ValueError("Invalid source or circuit data")
        y = self.y + circuit
        prefix = torch.broadcast_shapes(y.shape[:-2], v.shape[:-1])
        v = v.expand(*prefix, d)
        if d < k:
            a = y[..., d:, d:]
            b = -(y[..., d:, :d] @ v[..., None])
            scale = self.y.abs().amax() + circuit.abs().amax(dim=(-2, -1))
            if (a.abs().amax(dim=(-2, -1)) < 1e-12 * scale).any() or (
                torch.linalg.cond(a) > 1e12
            ).any():
                raise ArithmeticError("Poorly conditioned floating terminals")
            free = torch.linalg.solve(a, b)[..., 0]
            v = torch.cat((v, free), dim=-1)
        i = (y @ v[..., None])[..., 0]
        drive = i[..., :d]
        residual = torch.linalg.vector_norm(i[..., d:], dim=-1) / torch.linalg.vector_norm(
            drive, dim=-1
        ).clamp_min(1e-30)
        if not torch.all(residual <= 1e-10):
            raise ArithmeticError("Excessive circuit residual")
        loss = (v.conj() * (circuit @ v[..., None])[..., 0]).sum(-1).real / 2
        pin = (v[..., :d].conj() * drive).sum(-1).real / 2
        return Solution(v, drive, v @ self.current, pin, loss, residual)

    def circuit(self, edges):
        """Stamp reciprocal NT and lossless TL records in the prepared node order."""
        if not edges:
            return torch.zeros_like(self.y)
        p = self.plan
        loc = self.g.center[list(self.segments)]
        row, col, values = [], [], []
        for kind, i, j, v in edges:
            if kind == "TL":
                z0 = v[0]
                length = (
                    torch.linalg.vector_norm(loc[i] - loc[j])
                    if v[1] == 0
                    else v[1] / self.g.wavelength
                )
                phase = K * length
                if z0 == 0 or phase <= 0 or torch.sin(phase).abs() < 1e-10:
                    raise ArithmeticError("Invalid or degenerate transmission line")
                base = -1j / (abs(z0) * torch.tan(phase))
                aa = base + complex(*v[2:4])
                ab = 1j / (z0 * torch.sin(phase))
                bb = base + complex(*v[4:6])
            elif kind == "NT":
                aa, ab, bb = (p.alg.arr(complex(*v[k : k + 2]), "complex128") for k in (0, 2, 4))
            else:
                raise ValueError("Unsupported circuit")
            row.extend([i, i, j, j])
            col.extend([i, j, i, j])
            values.extend([aa, ab, ab, bb])
        index = (p.alg.arr(row, "int64"), p.alg.arr(col, "int64"))
        return torch.zeros_like(self.y).index_put(index, torch.stack(values), accumulate=True)
