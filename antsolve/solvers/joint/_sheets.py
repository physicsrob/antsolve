"""Real part of the scalar Green function between free and bound charges.

Use the same measured sheet basis in every block. Only the lift into
this basis distinguishes metal divergence from polarization charge.
A curved wall contributes constant and linear mean shapes plus angular
harmonics. Each annular end has a separate mean charge expansion.
"""

from dataclasses import replace

import numpy as np
import torch

from . import _coverage, _polarization, gradients, round
from .assembly import live
from .types import _tensor


def count(body):
    """Number of free charge functions on one metal body."""
    if isinstance(body, round.RoundTube):
        return _polarization.sizes(body)[0]
    return len(body.triangles)


def divergence(body, k):
    """Map metal current to charge coefficients, including divergence/k."""
    lift = np.zeros((count(body), body.n))
    if isinstance(body, round.RoundTube):
        row, col, weight = round.triplets(body, k)[1]
        lift[row, col] = weight
    else:
        # Each RWG half-edge has signed unit integrated divergence.
        row, local = np.nonzero(body.mapping)
        edges = body.mapping[row, local]
        lift[row, abs(edges) - 1] = np.sign(edges) / k
    return torch.from_numpy(lift)


def _self(tube, b, order, derivative, k):
    from . import _shell

    options = dict(order=order, derivative=derivative, k=k)
    cylinders = _shell.gram(tube, b, **options)
    if tube.closed:
        return cylinders
    from . import _cap_pair, _cap_self, _cap_side

    local = dict(local=True, **options)
    zero = np.zeros(3)
    same = _cap_self.gram(tube.a, b, **options)
    across = _cap_pair.gram(tube, tube, b, b, zero, **local)
    caps = np.block([[same, across], [across.T, same]])
    links = np.hstack([_cap_side.gram(tube, tube, b, r, zero, **local) for r in (tube.a, b)])
    return np.block([[cylinders, links.T], [links, caps]])


def gram(tube, radius, order, cache, *, k, coverage=None):
    """Keep one fixed radius per tube. No AD graph survives a solve."""

    def evaluate(x, derivative):
        b = x.item()
        key = b, k, order, coverage
        entry = cache.get(tube)
        if not derivative and entry is not None and entry[0] == key:
            return torch.from_numpy(entry[1])
        if coverage is None:
            array = _self(tube, b, order, derivative, k)
        else:
            from . import _coverage_gram

            array = _coverage_gram.gram(tube, b, order, derivative, k, *coverage)
        if derivative:
            return torch.from_numpy(array[None])
        cache[tube] = (key, array)
        return torch.from_numpy(array)

    if live(radius):
        return gradients._Matrix.apply(evaluate, radius.reshape(1))
    return evaluate(radius, False)


def _component(target, source, offset, rt, rs, order, k, cap_t, cap_s):
    """One pair of circular sheets, end annuli or a sheet and a triangle."""
    from . import _cap_pair, _cap_side, _shell_face, _shell_pair

    if cap_s and rt is not None and not cap_t:
        return _component(source, target, -offset, rs, rt, order, k, True, False).T

    def evaluate(x, derivative):
        data = x.numpy(force=True)
        options = dict(order=order, derivative=derivative, k=k)
        if rt is None:
            method = _shell_face.caps if cap_s else _shell_face.gram
            array = method(target, source, data[3], data[:3], **options)
        else:
            kernel = _cap_pair if cap_s else _cap_side if cap_t else _shell_pair
            array = kernel.gram(target, source, data[3], data[4], data[:3], **options)
        return torch.from_numpy(array)

    radii = rs[None] if rt is None else torch.stack((rt, rs))
    params = torch.cat((offset, radii))
    if live(params):
        return gradients._Matrix.apply(evaluate, params)
    return evaluate(params, False)


def _components(tube, layer):
    if not isinstance(tube, round.RoundTube):
        return [(None, False)]
    parts = [(_tensor(tube.a, "metal radius", real=True), False)]
    if layer is not None:
        parts.append((layer.outer_radius, False))
        if not tube.closed:
            parts.append((layer.outer_radius, True))
    return parts


def _mirror(tube):
    """Keep a right-handed frame by reversing the angular coordinate."""
    reflection = np.array([1.0, 1.0, -1.0])
    return replace(
        tube,
        origin=tube.origin * reflection,
        tangent=tube.tangent * reflection,
        e1=tube.e1 * reflection,
        e2=-tube.e2 * reflection,
        curvature=tube.curvature * [1, -1],
    )


def _image_sources(sources):
    """Reflect charge shapes, including the negative PEC image sign."""
    result = []
    for body, _, cap in sources:
        # Reversing phi cancels the PEC sign only for sine modes.
        sign = -1.0
        if not cap and body.m:
            parity = -np.ones((body.panels, 2 * body.m + 2))
            parity[:, 2::2] = 1
            sign = torch.from_numpy(parity.ravel())
        result.append((_mirror(body), sign))
    return result


def _pair(targets, sources, offset, order, k, image, diagonal):
    """Combine direct and PEC reactions one component at a time."""
    if image is not None:
        mirrors, displacement = image
    elif diagonal is not None:
        return diagonal
    rows = []
    start = 0
    for target, rt, ct in targets:
        row = []
        column = 0
        for index, (source, rs, cs) in enumerate(sources):
            if diagonal is None:
                direct = _component(target, source, offset, rt, rs, order, k, ct, cs)
            if image is None:
                row.append(direct)
                continue
            mirror, sign = mirrors[index]
            reflected = _component(target, mirror, displacement, rt, rs, order, k, ct, cs)
            if diagonal is not None:
                height, width = reflected.shape
                direct = diagonal[start : start + height, column : column + width]
                column += width
            row.append(direct + sign * reflected)
        rows.append(torch.cat(row, dim=1))
        start += len(rows[-1])
    return torch.cat(rows)


def interactions(metals, shifts, layers, order, mutual_order, cache, *, k, trace, pec=False):
    """Return DᵀGD and DᵀG restricted to the free charge columns.

    The left index always carries a jacket. Include uncoated metal in
    the free-charge columns. Each jacket sees every other one. The
    mixed triangle/cylinder kernel requires a triangle test surface.
    """

    def components(i):
        body, layer = metals[i], layers[i]
        if isinstance(layer, _coverage.Coverage):
            from . import _coverage_gram

            return _coverage_gram.components(body, layer)
        return [(body, radius, cap) for radius, cap in _components(body, layer)]

    sheets = {}
    for i in trace:
        layer = layers[i]
        coverage = None
        if isinstance(layer, _coverage.Coverage):
            coverage = layer.inner_radius, layer.intervals
        diagonal = gram(metals[i], layer.outer_radius, order, cache, k=k, coverage=coverage)
        sources = components(i)
        if pec:
            mirrors = _image_sources(sources)
            shift = shifts[i] * shifts[i].new_tensor([1, 1, -1])
        for j in range(len(metals)):
            if j < i and j in trace:
                continue
            block = _pair(
                sources if i == j else components(j),
                sources,
                None if i == j else shifts[j] - shifts[i],
                mutual_order,
                k,
                (mirrors, shifts[j] - shift) if pec else None,
                diagonal if i == j else None,
            )
            if i != j:
                sheets[i, j] = block.T
            if j in trace:
                sheets[j, i] = block

    bound, free = [], []
    for i, test in trace.items():
        projected = [test.T @ sheets[i, j] for j in range(len(metals))]
        bound.append(torch.cat([projected[j] @ trial for j, trial in trace.items()], dim=1))
        free.append(torch.cat([x[:, : count(metals[j])] for j, x in enumerate(projected)], dim=1))
    interaction = torch.cat(bound)
    return 0.5 * (interaction + interaction.T), torch.cat(free)
