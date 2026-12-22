"""Recover the volume currents for one fixed solution of the driven problem."""

from unittest.mock import patch

import numpy as np
import torch

from examples.feeder_wall import EPS as WALL
from antsolve import DefaultSolver
from antsolve.solvers.joint import Jacket, _jacket, _polarization

from ..axial.routed import CASES, EPS, MESHES, make_port
from ..site.study import SLEEVE, model


def problem(name):
    if name == "site":
        return model("guide"), SLEEVE, WALL
    length, span, hz, a, b = CASES["wide"]
    panels, parts, order = MESHES["fine"]
    port = make_port(length, span, a, panels, parts)
    system = DefaultSolver().prepare_surfaces(port, frequency_hz=hz, order=order)
    return system, Jacket(b, EPS["lossy"]), None


def solve(system, layer, wall):
    """Keep the linear polarization response from the surface solve."""
    capture = []
    eliminate = _jacket.eliminate

    def record(*args, **kwargs):
        operator = eliminate(*args, **kwargs)
        capture.append(operator.field)
        return operator

    with patch.object(_jacket, "eliminate", record):
        state = system.solve(jacket=layer, epsilon_r=wall)
    j, h = state.currents[0].j, state._sources[0].j
    (field,) = capture
    y = field[:, :-1] @ h + field[:, -1]
    p = (layer.epsilon_r - 1) * y
    return dict(
        j=j.numpy(),
        h=h.numpy(),
        p=p.numpy(),
        heat=state.jacket_losses.item(),
        impedance=state.impedance.item(),
    )


def strips(tube, outer, probes, order):
    """Bisect in arclength near observations and group similar angular rules."""
    n = np.arange(tube.panels)
    lo, hi = np.zeros_like(tube.length), np.ones_like(tube.length)
    groups = {}
    for _ in range(40):
        mid = (lo + hi) / 2
        count = np.full(len(mid), order + tube.m + 1)
        split = np.zeros_like(n, dtype=bool)
        if len(probes):
            center = tube.frame(n, mid)[0]
            distance = np.linalg.norm(center[:, None] - probes, axis=-1).min(axis=1)
            extent = tube.length[n] * (hi - lo) / 2
            split = extent > 0.45 * (distance - outer)
            # Lower bound on distance from the local center to a probe.
            # log(distance/b) bounds the strip of angular analyticity.
            alpha = np.log((distance[~split] - extent[~split]) / outer)
            rings = np.ceil((3 * order / alpha + tube.m + 4) / 8).astype(int)
            count[~split] = np.maximum(count[~split], 8 * rings)
        for angles in np.unique(count[~split]):
            keep = (~split) & (count == angles)
            groups.setdefault(angles, []).append((n[keep], lo[keep], hi[keep]))
        if not split.any():
            break
        n = np.tile(n[split], 2)
        lo, hi = np.r_[lo[split], mid[split]], np.r_[mid[split], hi[split]]
    else:
        raise ValueError("an observation is too close to the jacket")
    x, w = np.polynomial.legendre.leggauss(order)
    for angles, pieces in groups.items():
        panels, lo, hi = (np.concatenate(values) for values in zip(*pieces, strict=True))
        u = lo[:, None] + (hi - lo)[:, None] * (1 + x) / 2
        ds = (tube.length[panels] * (hi - lo))[:, None] * w / 2
        yield angles, np.repeat(panels, order), u.ravel(), ds.ravel()


def components(tube, outer, coeff, panels, u, phi, radial):
    """Return 2πrh times radial and hoop P, and 2πr times axial P."""
    x, _, eta, axial, extra, slopes = radial
    p = 2 * tube.m + 1
    left, right, bubble = coeff[:, 2 * p : 3 * p], coeff[:, 3 * p : 4 * p], coeff[:, 4 * p]
    v = u[:, None]
    w = (1 - v) * left + v * right
    w[:, 0] += 4 * u * (1 - u) * bubble
    dw = right - left
    dw[:, 0] += 4 * (1 - 2 * u) * bubble
    scale = tube.a / tube.length[panels, None]
    f = -eta[None, :, None] * (scale * dw)[:, None]
    s = axial[None, :, None] * w[:, None]
    f[:, :, 0] += (coeff[:, 0] + (1 - 2 * u) * coeff[:, 2 * p - 1])[:, None]

    left, right, bubble = np.split(coeff[:, 4 * p + 1 :], 3, axis=1)
    f[:, :, 0] -= (scale * (right - left + 4 * (1 - 2 * v) * bubble)) @ extra.T
    s[:, :, 0] += ((1 - v) * left + v * right + 4 * v * (1 - v) * bubble) @ slopes.T
    # Only m=0 and m=1 are used. The first harmonic profiles are even
    # and odd in log radius, with the hoop field fixed by zero divergence.
    if not tube.m:
        return f, 0, s
    if tube.m != 1:
        raise ValueError("this comparison uses at most the first harmonic")
    basis = np.stack((np.ones_like(phi), np.cos(phi), np.sin(phi)))
    half = np.log(outer / tube.a) / 2
    sh, ch = (fn(np.log(x) - half)[:, None] for fn in (np.sinh, np.cosh))
    even = coeff[:, None, 1:3] / np.cosh(half)
    odd = coeff[:, None, 3:5] / np.sinh(half)
    f[:, :, 1:] += even * ch + odd * sh
    hoop = (even * sh + odd * ch) @ np.stack((-np.sin(phi), np.cos(phi)))
    return f @ basis, hoop, s @ basis


def samples(tube, outer, local, probes, order):
    """Yield position, weighted P dV and the corresponding integral of |P|²."""
    delta = torch.as_tensor((outer - tube.a) / tube.a, dtype=torch.float64, device="cpu")
    radial = tuple(x.numpy() for x in _polarization._profiles(delta, 2 * order))
    r = tube.a * radial[0]
    dr = 2 * np.pi * r * radial[1]
    for n, labels, fraction, weight in strips(tube, outer, probes, order):
        phi = 2 * np.pi * np.arange(n) / n
        dirs = np.stack((np.cos(phi), np.sin(phi)))
        step = max(1, 65536 // (n * len(r)))
        for i in range(0, len(labels), step):
            cells = slice(i, i + step)
            panels, u = labels[cells], fraction[cells]
            center, tangent, e1, e2 = tube.frame(panels, u)
            normal = dirs[0, :, None] * e1[:, None] + dirs[1, :, None] * e2[:, None]
            hoop = np.cross(tangent[:, None], normal)
            h = 1 - r[:, None] * (tube.curvature[panels] @ dirs)[:, None]
            points = center[:, None, None] + r[:, None, None] * normal[:, None]
            f, az, s = components(tube, outer, local[panels], panels, u, phi, radial)
            field = f[..., None] * normal[:, None] + (h * s)[..., None] * tangent[:, None, None]
            if tube.m:
                field += az[..., None] * hoop[:, None]
            w = weight[cells, None, None] * dr[:, None] / n
            energy = np.sum(np.sum(abs(field) ** 2, axis=-1) * w / (2 * np.pi * r[:, None] * h))
            yield points.reshape(-1, 3), (w[..., None] * field).reshape(-1, 3), energy
