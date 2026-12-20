"""Integrate the two parallel runs before projecting onto the support harmonics."""

from ctypes import CDLL, c_double, c_int
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import subprocess

import numpy as np
from scipy.special import roots_legendre

from experiments.bends import fields, surface

from . import reactions
from .mast import CENTER_Z, HALF, K, RADIUS, axis
from .tables import ETA


@lru_cache(maxsize=1)
def kernel():
    source = Path(__file__).with_name("line.cpp")
    with TemporaryDirectory(prefix="straight-reaction-") as root:
        path = Path(root) / "line.so"
        subprocess.run(
            [
                os.environ.get("CXX", "g++"),
                "-std=c++17",
                "-O3",
                "-fno-math-errno",
                "-fPIC",
                "-shared",
                str(source),
                "-o",
                str(path),
            ],
            check=True,
        )
        lib = CDLL(str(path))
        real = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
        dest = np.ctypeslib.ndpointer(dtype=np.complex128, flags="C_CONTIGUOUS,WRITEABLE")
        f = lib.straight
        f.argtypes = [c_int, c_int, c_double, c_double, real, real, real, dest]
        f.restype = None
        return f


def integrals(length, start, r2, dy):
    """Physical integrals in three nodal slots, with the +y support derivative."""
    a, rr, y = [np.ascontiguousarray(x, dtype=np.float64) for x in (start, r2, dy)]
    if rr.shape != y.shape or a.ndim != 1 or not len(a) or not rr.size:
        raise ValueError("invalid shapes for the parallel integral")
    if not 0.3 <= length <= 0.65 or rr.min() <= 0 or rr.max() > 0.01 or np.max(abs(a)) > 13:
        raise ValueError("outside the short-series interval")
    out = np.empty((len(a), *rr.shape, 2, 3), np.complex128)
    kernel()(len(a), rr.size, length, K, a, rr, y, out)
    return out


@dataclass(frozen=True)
class Rule:
    angle: int = 96
    around: int = 16
    order: int = 10
    other_angle: int = 48
    other_around: int = 10
    distant: reactions.Rule = reactions.Rule(axial=8, around=10, radial=20, decay=22)


def support_angles(za, zb, clearance, axial, order):
    """Resolve both projected panel endpoints, including the cylindrical rims."""
    ends = np.array([za, zb])
    pole = np.arccos((ends - CENTER_Z + 1j * clearance) / HALF)
    ordinary = np.linspace(0, np.pi, 1 + int(np.ceil(np.pi * axial / 10)))
    layers = 2.0 ** np.arange(16)
    cuts = [ordinary]
    for p in pole:
        positions = p.real + abs(p.imag) * np.r_[-layers, 0, layers]
        cuts.append(positions[(positions > 0) & (positions < np.pi)])
    cuts = np.unique(np.concatenate(cuts))
    w = np.diff(cuts) / 2
    nodes, weights = roots_legendre(order)
    theta = (cuts[:-1, None] + w[:, None] * (1 + nodes)).ravel()
    return theta, np.outer(w, weights).ravel()


def series(tube, index, mast, gap, rule):
    """Support Fourier moments integrated against three wire interpolation slots."""
    phi = (2 * np.pi / rule.around) * np.arange(rule.around)
    p = (2 * np.pi / rule.angle) * np.arange(rule.angle)
    a = tube.origin[index]
    sign = tube.tangent[index, 2]
    length = float(tube.length[index])
    sample = a + tube.a * (
        np.outer(np.cos(phi), tube.e1[index]) + np.outer(np.sin(phi), tube.e2[index])
    )
    dx = RADIUS * np.cos(p)[:, None] - sample[:, 0]
    dy = axis(gap) + RADIUS * np.sin(p)[:, None] - sample[:, 1]
    rr = dx**2 + dy**2
    clearance = abs(axis(gap) - a[1]) - RADIUS - tube.a
    theta, w = support_angles(a[2], a[2] + sign * length, clearance, mast.axial, rule.order)
    start = sign * (a[2] - CENTER_Z - HALF * np.cos(theta))
    angular = fields.modes(p, mast.angular + 1).T / rule.angle
    axial = w * np.cos(np.outer(np.arange(mast.axial + 2), theta))
    raw = integrals(length, start, rr, dy).reshape(len(theta), rule.angle, -1)
    groups = angular @ raw
    del raw
    data = axial @ groups.reshape(len(theta), -1)
    data = data.reshape(mast.axial + 2, len(angular), len(phi), 2, 3)
    data = data.transpose(3, 4, 2, 1, 0).reshape(2, 3 * len(phi), len(angular), -1)
    for value in data:
        yield (
            np.concatenate((value[:, :1], value[:, 1::2]), axis=1),
            np.pad(value[:, 2::2], ((0, 0), (1, 0), (0, 0))),
        )


def project(mast, tests, pairs, out):
    """Only the active columns on a given wire panel enter this projection."""
    columns = np.unique(np.concatenate([x.nonzero()[0] for x in tests]))
    part = [a[columns] for a in tests]
    for slot, (cs, sn) in enumerate(pairs):
        small = np.zeros((len(columns), mast.size), complex)
        reactions._reduce(mast, part, cs, sn, small)
        out[slot, columns] += small


def straight(tube, index, m, maps, mast, gap, rule, out):
    """Project one wire panel with exact polynomial interpolation in u."""
    fast = abs(tube.origin[index, 1] - axis(gap)) > 0.050
    if fast:
        rule = Rule(rule.other_angle, rule.other_around, rule.order)
    phi = np.arange(rule.around) * (2 * np.pi / rule.around)
    idx = np.full(3 * len(phi), index)
    u = np.repeat([0, 0.5, 1], len(phi))
    _, q = reactions.tests(tube, m, maps, idx, u, np.tile(phi, 3), np.full(len(u), 1 / len(phi)))
    project(mast, q, series(tube, index, mast, gap, rule), out)


def runs(tube):
    return (abs(tube.tangent[:, 2]) == 1) & (tube.length > 0.3) & ~tube.curvature.any(axis=1)


def far(tube, m, maps, mast, gap, rule, out):
    """Retain the previous independent kernel on arms, turns and short end panels."""
    skip = runs(tube)
    for i, u, phi, w in reactions.samples(tube, gap, rule.distant):
        keep = ~skip[i]
        if not np.any(keep):
            continue
        loc = np.flatnonzero(keep)
        for a in range(0, len(loc), 384):
            j = loc[a : a + 384]
            xyz, q = reactions.tests(tube, m, maps, i[j], u[j], phi[j], w[j])
            project(mast, q, reactions._moments(mast, xyz, gap, rule.distant, True), out)


def mutual(tube, m, mast, gap, rule=Rule()):
    if not 0.0029 <= gap < 0.007:
        raise ValueError("only the supplied few-millimetre fixture")
    maps = surface._maps(tube, m, True)
    out = np.zeros((2, maps[0].shape[1], mast.size), complex)
    for index in np.flatnonzero(runs(tube)):
        straight(tube, index, m, maps, mast, gap, rule, out)
    far(tube, m, maps, mast, gap, rule, out)
    out *= 1j * ETA * K
    return out.transpose(0, 2, 1)
