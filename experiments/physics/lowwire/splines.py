"""Keep Antsolve's direct block, grading and voltage tests. Change the reflected block only."""

from functools import lru_cache

import numpy as np
import torch

from antsolve import DefaultSolver
from antsolve.kernels import somnec
from antsolve.solvers.problem import Conditions, Voltage

from ...galerkin import reference as tube
from ...solvers.default.earth import MHZ, model

from .solve import Result, far, solve
from .spectrum import K, MATERIALS, dielectric


def prepare(arm, height_mm, *, conditions=Conditions()):
    wires, sampling = model(height_mm, arm, arm // 4)
    return DefaultSolver().prepare(wires, sampling, MHZ * 1e6, conditions=conditions, retain=True)


def rhs(system):
    ((sl, w),) = system.cells.weights((Voltage(1, 1.0),))
    return np.asarray(w) @ system.mean.numpy()[sl].real


class Spline:
    """Real cosine transforms of the even combinations of trial functions."""

    def __init__(self, arm):
        s = prepare(arm, 3)
        n = s.plan.n
        symmetry = np.eye(n)[:, : (n + 1) // 2]
        symmetry += symmetry[::-1].copy()
        self.own = symmetry.T @ s.matrix.numpy() @ symmetry
        self.drive = rhs(s) @ symmetry
        self.trial = s.trial.real.numpy().reshape(3 * n, n) @ symmetry
        g = s.geometry
        scale = g.wavelength.item() / tube.HALF_LENGTH_M
        self.center = g.center[:, 0].numpy() * scale
        self.half = g.length.numpy() * scale / 2
        direct = s.excite((Voltage(1, 1.0),)).port_currents_a.item()
        y = self.drive @ np.linalg.solve(self.own, self.drive)
        np.testing.assert_allclose(y, direct, rtol=1e-10)

    def basis(self, q):
        chunks = []
        for start in range(0, len(q), 1024):
            r = q[start : start + 1024, None]
            x = r * self.half
            t = K * self.half
            p = r * self.center
            c = 2 * self.half * np.cos(p)
            s = 2 * self.half * np.sin(p)
            m = np.sinc(x / np.pi)
            a, b = np.sinc((x - t) / np.pi), np.sinc((x + t) / np.pi)
            vals = np.stack((m * c, (b - a) * s / 2, ((a + b) / 2 - m) * c), axis=-1)
            chunks.append(vals.reshape(len(r), -1) @ self.trial)
        return np.vstack(chunks).T.copy()

    def radiation(self, values):
        def transform(q):
            return (values @ self.basis(q.ravel())).reshape(q.shape)

        return transform


@lru_cache(maxsize=3)
def splines(arm):
    return Spline(arm)


def direct(arm, h, eps, spec, methods=("ring",)):
    s = splines(arm)
    basis = s.basis(spec.q)
    for name in methods:
        (result,) = solve(h, eps, spec, basis, s.own, s.drive, s.radiation, name)
        yield name, result


@lru_cache(maxsize=3)
def conditions(name):
    ground = MATERIALS[name]
    table = somnec.generate(*ground, MHZ)
    np.testing.assert_allclose(table.epsc, dielectric(name), rtol=1e-9)
    return Conditions(ground=ground, sommerfeld_table=table)


def default(arm, height_mm, name):
    """GN 2 solve on the original three spans. Integrate upper-hemisphere power."""
    cond = conditions(name)
    s = prepare(arm, height_mm, conditions=cond)
    response = s.excite((Voltage(1, 1.0),))
    impedance = 1 / response.port_currents_a.item()
    coeff = np.linalg.solve(s.matrix.numpy(), rhs(s))
    partial = ((coeff + coeff[::-1]) / 2)[: (len(coeff) + 1) // 2]
    if len(coeff) % 2:
        partial[-1] *= 0.5
    projection = splines(arm)
    np.testing.assert_allclose(impedance * (projection.drive @ partial), 1, rtol=1e-8)
    h = height_mm * 1e-3 / tube.HALF_LENGTH_M
    field, air, _ = far(h, dielectric(name), projection.radiation(partial), ring=False)
    # Cross-check both polarizations against the actual public field response.
    theta = torch.tensor([60.0, 37.0], dtype=torch.float64) * np.pi / 180
    t, p = response.far_field(theta, theta.new_tensor([np.pi / 2, 0]))
    measured = np.array([p[0].item(), t[1].item()])
    np.testing.assert_allclose(field, measured, rtol=1e-6)
    return Result(impedance, measured, air, complex(np.nan, np.nan), np.nan, np.nan)
