"""Radius and step derivatives at fixed feed, length, mesh topology and frequency."""

from dataclasses import replace

import numpy as np
import torch

from .cases import default, single


def displace(mesh, template, shape):
    """Move every node with its parent leg on the single-step control."""
    z, a = mesh.nodes.T
    z = np.interp(z, template.ends, shape.ends)
    right = template.radii[-1]
    a = right + (a - right) * (shape.radii[0] - right) / (template.radii[0] - right)
    keep = (np.diff(z) != 0) | (np.diff(a) != 0)
    # At equal radii the exactly collapsed radial rows have no area.
    return replace(mesh, nodes=np.stack((z, a), axis=1)[np.r_[True, keep]], drive=mesh.drive[keep])


def derivatives(center, scale=3):
    x = torch.tensor([center, 0.0], dtype=torch.float64, requires_grad=True)
    shape = single(left_mm=x[0], offset_mm=x[1])
    z, _ = default(shape, scale, shape.mhz)
    (re,) = torch.autograd.grad(z.real, x, retain_graph=True)
    (im,) = torch.autograd.grad(z.imag, x)
    return (re + 1j * im).numpy()


def sweep(center, scale, depth, steps):
    """The smallest nonzero shoulder sets the grading for a collapse sequence."""
    template = single(left_mm=center if center != 1 else 1 + min(steps))
    mesh = template.mesh(scale, depth)

    def values(dr, dz):
        shape = single(left_mm=center + dr, offset_mm=dz)
        m = displace(mesh, template, shape)
        states = m.solve(shape.mhz)
        answers = {key: v[0] for key, v in states.items()}
        if center + dr == 1:
            answers = dict.fromkeys(("shell", "bridge", "tied"), answers["shell"])
        if scale == 6:
            answers["default"] = default(shape, 3, shape.mhz)[0].item()
        return answers

    base = values(0.0, 0.0) if center == 1 else None
    for h in steps:
        for axis in (["radius"] if center == 1 else ["radius", "position"]):
            delta = h if axis == "radius" else 50 * h
            a = values(-h, 0.0) if axis == "radius" else values(0.0, -delta)
            b = values(h, 0.0) if axis == "radius" else values(0.0, delta)
            for key in a:
                if base is None:
                    yield key, axis, delta, (b[key] - a[key]) / (2 * delta)
                else:
                    yield key, axis, -h, (base[key] - a[key]) / h
                    yield key, axis, h, (b[key] - base[key]) / h
