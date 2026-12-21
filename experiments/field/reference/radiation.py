"""Sky and material powers by a separate angular integral of solved currents."""

from dataclasses import dataclass

import numpy as np
from scipy.special import roots_legendre

from experiments.assembly.wirecheck.cylinders import N, P, Q
from experiments.assembly.wirecheck.mast import K
from experiments.assembly.wirecheck.tables import ETA

from .dyad import EPS, SCALE


@dataclass(frozen=True)
class Rule:
    radial: int = 14
    around: int = 32
    tail: int = 38


def boundary(mu):
    """Fresnel field multipliers and transmitted power weights from admittance."""
    v = np.sqrt(EPS - 1 + mu**2)
    te, tm = mu + v, EPS * mu + v
    reflection = np.column_stack(((mu - v) / te, (EPS * mu - v) / tm))
    transmission = np.column_stack(
        (v.real * abs(2 * mu / te) ** 2 / abs(mu), abs(mu) * (EPS / v).real * abs(2 * v / tm) ** 2)
    )
    return reflection, transmission


def modes(xyz, current, mu, u, c, s):
    """Downward TE and TM current transforms. Negate mu for an upward wave."""
    result = np.empty((len(mu), 2), complex)
    step = max(1, 262144 // len(xyz))
    for start in range(0, len(mu), step):
        sl = slice(start, start + step)
        direction = np.column_stack((u[sl] * c[sl], u[sl] * s[sl], -mu[sl]))
        v = np.exp((1j * K * direction) @ xyz.T) @ current
        result[sl, 0] = -s[sl] * v[:, 0] + c[sl] * v[:, 1]
        result[sl, 1] = -mu[sl] * (c[sl] * v[:, 0] + s[sl] * v[:, 1]) - u[sl] * v[:, 2]
    return result


def field(xyz, current, soil):
    """Both transverse components along the globally fixed oblique direction."""
    u = np.linalg.norm(N[:2])
    c, s = N[:2] / u
    mu = N[2:3]
    ray = [np.array([v]) for v in (u, c, s)]
    value = modes(xyz, current, -mu, *ray)
    if soil:
        r, _ = boundary(mu)
        value += r * modes(xyz, current, mu, *ray)
    basis = np.array([[-s, c, 0], [mu[0] * c, mu[0] * s, -u]])
    cartesian = (-1j * K * ETA / (4 * np.pi)) * (value[0] @ basis)
    return np.array([P @ cartesian, Q @ cartesian])


def grid(rule, clearance, evanescent):
    if evanescent:
        stop = rule.tail / (2 * K * clearance)
        ends = np.array([0, 0.1, 0.5, 1.8, 4, 8, 15, 30, 60, 120])
        ends = np.r_[ends[ends < stop], stop]
    else:
        ends = np.array([0, 0.18, 1.0])
    x, w = roots_legendre(rule.radial)
    half = np.diff(ends) / 2
    values = (ends[:-1, None] + np.outer(half, x + 1)).ravel()
    weights = np.outer(half, w).ravel()
    phi = (np.arange(rule.around) + 0.5) * (2 * np.pi / rule.around)
    mu = np.repeat(values, rule.around)
    if evanescent:
        mu = -1j * mu
    return (
        mu,
        np.sqrt((1 - mu**2).real),
        np.tile(np.cos(phi), len(values)),
        np.tile(np.sin(phi), len(values)),
        np.repeat(weights / rule.around, rule.around),
    )


def flux(xyz, current, soil, rule=Rule()):
    """Use physical admittances in both transmission integrals, without a work residual."""
    if xyz[:, 2].min() <= 0:
        raise ValueError("expect conductors above the interface")
    sky, prop, evan = 0.0, 0.0, 0.0
    for ev in (False, True) if soil else (False,):
        mu, u, c, s, w = grid(rule, xyz[:, 2].min(), ev)
        down = modes(xyz, current, mu, u, c, s)
        r, t = boundary(mu) if soil else (0, 1)
        power = w @ (t * abs(down) ** 2).sum(axis=1)
        if ev:
            evan = power
        else:
            prop = power
            up = modes(xyz, current, -mu, u, c, s)
            sky = w @ (abs(up + r * down) ** 2).sum(axis=1)
    return np.array([sky, prop, evan]) * (SCALE / 4)
