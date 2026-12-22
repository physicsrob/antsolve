"""A fixed 16-sided copper loop driven by a one-volt peak source."""

from dataclasses import dataclass
from math import pi

import numpy as np
import torch

from antsolve import DefaultSolver
from antsolve.kernels import NEC2
from antsolve.solvers.problem import Conditions, Conductivity, Distributed, Sampling, Wires

from .solid import RADIUS, SIGMA, SPEED, shipped


@dataclass(frozen=True)
class Port:
    impedance: complex
    heat: float
    radiation: float
    wire_error: float
    balance: float


def _integrate(response, resistance, order):
    """Line-current Gauss integration followed by a direct radiation integral."""
    g = response._geometry
    length, center, direction = (v.numpy() for v in (g.length, g.center, g.direction))
    a, b, c = (v.numpy() for v in response._abc)
    t, w = np.polynomial.legendre.leggauss(order)
    distance = t[:, None] * length / 2  # wavelengths
    phase = NEC2.two_pi * distance
    current = a + b * np.sin(phase) + c * np.cos(phase)
    ds = w[:, None] * length / 2
    heat = 0.5 * resistance * g.wavelength.item() * np.sum(ds * abs(current) ** 2)

    # Project the spatial Fourier transform onto the plane normal to each ray.
    points = center + distance[..., None] * direction
    moment = (current * ds)[..., None] * direction
    phi, mu = np.meshgrid(np.arange(2 * order) * pi / order, t)
    sine = np.sqrt(1 - mu**2)
    rays = np.stack((sine * np.cos(phi), sine * np.sin(phi), mu), axis=-1).reshape(-1, 3)
    kernel = np.exp(1j * NEC2.two_pi * (rays @ points.reshape(-1, 3).T))
    transform = kernel @ moment.reshape(-1, 3)
    transverse = transform - rays * np.sum(rays * transform, axis=1, keepdims=True)
    intensity = np.sum(abs(transverse) ** 2, axis=1) * NEC2.eta / 2 * (NEC2.two_pi / (4 * pi)) ** 2
    radiation = 2 * pi * (w @ intensity.reshape(order, -1).mean(axis=1))
    return heat, radiation


def loop(f, law, cuts, order=8):
    n = 16
    angle = 2 * pi * np.arange(n) / n
    vertices = np.stack((np.cos(angle), np.sin(angle), np.zeros(n)), axis=1)
    points = torch.from_numpy(vertices * (0.07 / (2 * np.sin(pi / n))))
    ends = tuple((i, (i + 1) % n) for i in range(n))
    wires = Wires(tuple(points), ends, (points.new_tensor(RADIUS),) * n)
    mesh = Sampling.from_counts((3,) * n, cuts)
    z = law(points.new_tensor(f), RADIUS, SIGMA).item()
    if law is shipped:
        loads = tuple(Conductivity(i, SIGMA) for i in range(n))
    else:
        # Recompute LD 2 for each frequency, compensating its independent jw scale.
        inductance = z.imag * (SPEED / f) / NEC2.load_scale
        loads = tuple(Distributed(i, z.real, inductance, 0.0) for i in range(n))
    system = DefaultSolver().prepare(wires, mesh, f, conditions=Conditions(loads=loads))
    result = system.excite((mesh.voltage_on_segment(2, 1),))
    current = result.port_currents_a[0].item()
    heat, radiation = _integrate(result, z.real, order)
    return Port(
        1 / current,
        heat,
        radiation,
        heat / result.loss_w.item() - 1,
        (heat + radiation) / (current.real / 2) - 1,
    )
