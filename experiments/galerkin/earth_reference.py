"""A horizontal open tube above a half-space. Global modes, no NEC imports.

Use the SciPy research environment. The formulation and normalization
are in earth_reference.md. Phasors have exp(+i omega t) time dependence.
"""

from argparse import ArgumentParser
import csv
from itertools import product
from math import pi
import sys

import numpy as np
from scipy import special

from . import pair_reference as pair
from . import reference as tube
from .earth_cases import ADDITIONAL, MEDIA

MHZ = 300
K = tube.electrical_length(MHZ * 1e6)

SCALE = tube.ETA * K**2 / (32 * pi**2)


def dielectric(name):
    eps, sigma = MEDIA[name]
    return eps - 1j * 59.96 * (299.8 / MHZ) * sigma


def fresnel(mu, epsilon):
    """mu is real on outgoing waves and negative imaginary on decaying waves."""
    if epsilon is None:
        return -np.ones_like(mu), np.ones_like(mu)
    soil = np.sqrt(mu**2 + epsilon - 1)
    return (mu - soil) / (mu + soil), (epsilon * mu - soil) / (epsilon * mu + soil)


def axial(n, q):
    """Even axial modes times the circumferential average of one plane wave."""
    assert np.all(q > 0)
    index = np.argsort(q)
    bessel = tube.odd_bessels(n, q[index])
    ring = special.j0(tube.RHO * np.sqrt(np.maximum(K**2 - q**2, 0)))
    near = q > K
    ring[near] = special.i0(tube.RHO * np.sqrt(q[near] ** 2 - K**2))
    result = np.empty((len(q), n))
    result[index] = (bessel.T * tube.orders(n)) * (pi * ring[index] / q[index])[:, None]
    return result


def rule(n, endpoints):
    node, weight = special.roots_legendre(n)
    a, b = endpoints[:-1], endpoints[1:]
    half = ((b - a) / 2)[:, None]
    return (a[:, None] + half * (1 + node)).ravel(), (half * weight).ravel()


def evanescent(h, refined, epsilon, grazing):
    """Split at the soil transition and resolve its scale from the complex branch point."""
    stop = (56 if refined else 40) / (2 * K * (h - tube.RHO))
    branch = np.sqrt((epsilon if epsilon is not None else dielectric("soil")) - 1)
    extra = [branch.real + j * abs(branch.imag) for j in (-16, -4, -1, 0, 1, 4, 16)]
    cuts = [*np.arange(0, stop, 2), stop, *(x for x in [*extra, *grazing] if 0 < x < stop)]
    return rule(32 if refined else 16, np.unique(cuts))


def reflected(h, epsilon, refined):
    """Return the reflected impedance block and independent plane-flux weights."""
    n = 80 if refined else 64
    width = 64 if refined else 32
    phi = (np.arange(width) + 0.5) * pi / (2 * width)
    # At high conductivity the TM coefficient varies on scale |epsilon|^-1/2.
    grazing = [0.04, 0.16, 0.5] if epsilon is not None and abs(epsilon) > 100 else []
    mu, w = rule(48 if refined else 24, np.array([0.0, *grazing, 1.0]))
    s, ds = evanescent(h, refined, epsilon, grazing)
    propagating = len(mu) * width
    v = np.repeat(np.r_[mu, -1j * s], width)
    weights = (2 * pi / width) * np.repeat(np.r_[w, ds], width)
    angle = np.tile(phi, len(mu) + len(s))
    q = K * np.sqrt((1 - v**2).real) * np.cos(angle)
    b = axial(n, q)
    te, tm = fresnel(v, epsilon)
    a = np.sin(angle) ** 2
    c = np.cos(angle) ** 2
    up = np.exp(1j * K * h * v[:propagating])
    phase = np.exp(-2j * K * h * v)
    projection = a * te - c * (v**2) * tm
    amplitude = (4 * SCALE) * weights * phase * projection
    amplitude[propagating:] *= 1j
    matrix = b.T @ (amplitude[:, None] * b)

    # Independent Poynting flux through the sky and the interface, per
    # squared axial transform. Evanescent waves carry no far-zone power.
    far = slice(0, propagating)
    close = slice(propagating, None)
    pol = c * abs(v) ** 2
    sky = a[far] * abs(up + te[far] / up) ** 2 + pol[far] * abs(up - tm[far] / up) ** 2
    soil = a[far] * (1 - abs(te[far]) ** 2) + pol[far] * (1 - abs(tm[far]) ** 2)
    ev = -2 * phase[close].real * (a[close] * te[close].imag + pol[close] * tm[close].imag)

    def flux(coef):
        power = SCALE * weights * abs(b @ coef[:n]) ** 2
        return sky @ power[far], soil @ power[far], ev @ power[close]

    return matrix, flux


def samples(h, epsilon, coef):
    mu = np.cos(np.deg2rad([60, 37]))
    te, tm = fresnel(mu, epsilon)
    # x direction cosine at phi=90 and phi=0 respectively.
    u = np.array([0.0, np.sqrt(1 - mu[1] ** 2)])
    e = pair.field_amplitudes(u, coef[:, None], K)[:, 0]
    up = np.exp(1j * K * h * mu)
    return e[0] * (up[0] + te[0] / up[0]), -e[1] * (up[1] - tm[1] / up[1])


def results(additional=False):
    high = tube.high_integral(K, 1024, tube.CUTOFF, tube.PANEL_ORDER)
    own = tube.operator(K, high, tube.BRANCH_ORDER)
    cases = ADDITIONAL if additional else product((100, 250, 500), ("pec", "soil"))
    for mm, name in cases:
        h = mm * 0.001 / tube.HALF_LENGTH_M
        epsilon = None if name == "pec" else dielectric(name)
        if epsilon is None:
            image = pair.mutual(128, cutoff=256, k=K, spacing=2 * h)
        for refined in (False, True):
            block, flux = reflected(h, epsilon, refined)
            n = len(block)
            residual = None
            if epsilon is None:
                error = image.copy()
                error[:n, :n] += block
                residual = np.linalg.norm(error) / np.linalg.norm(image)
            for count in (512, 1024):
                z = own[:count, :count].copy()
                z[:n, :n] += block
                coef, _ = tube.currents(z)
                y = tube.excitation(count) @ coef
                sky, soil, ev = flux(coef)
                ep, et = samples(h, epsilon, coef)
                yield dict(
                    height_mm=mm,
                    ground=name,
                    refined=int(refined),
                    modes=count,
                    r_ohm=(1 / y).real,
                    x_ohm=(1 / y).imag,
                    accepted_w=y.real / 2,
                    air_w=sky,
                    earth_w=soil + ev,
                    evanescent_w=ev,
                    phi_real_v=ep.real,
                    phi_imag_v=ep.imag,
                    theta_real_v=et.real,
                    theta_imag_v=et.imag,
                    image_error=residual,
                    imbalance=(sky + soil + ev) / (y.real / 2) - 1,
                )


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--additional", action="store_true")
    writer = None
    for row in results(p.parse_args().additional):
        if writer is None:
            writer = csv.DictWriter(sys.stdout, row.keys(), lineterminator="\n")
            writer.writeheader()
        writer.writerow(row)
        sys.stdout.flush()
