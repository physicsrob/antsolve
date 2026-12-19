"""Exterior quadrature on a rectangular box with round conductor apertures."""

import numpy as np


def _piercings(spans, face, axis, bounds):
    holes = []
    for key, (a, b, r) in spans.items():
        a, b = np.array(a), np.array(b)
        delta = b - a
        # Test the entire physical wire against the face expanded by its
        # radius. A grazing cylinder or oblique cut needs a different hole.
        low, high = np.insert(bounds, axis, face, axis=0).T
        fixed = delta == 0
        if ((a[fixed] < low[fixed] - r) | (a[fixed] > high[fixed] + r)).any():
            continue
        moving = ~fixed
        t = ((np.stack((low - r, high + r)) - a)[:, moving]) / delta[moving]
        if max(0, t.min(0).max()) > min(1, t.max(0).min()):
            continue
        if key[0] is None:
            raise ValueError("keep the whole drive clear of the box faces")
        if not delta[axis] or moving.sum() != 1:
            raise ValueError("keep wires clear of box edges and faces except at normal crossings")
        if not min(a[axis], b[axis]) < face < max(a[axis], b[axis]):
            raise ValueError("move the face clear of physical wire ends and joints")
        p = np.delete(a, axis)
        if (p - r <= bounds[:, 0]).any() or (p + r >= bounds[:, 1]).any():
            raise ValueError("move the wire crossing clear of box edges")
        holes.append((p, r))
    return holes


def _tiles(bounds, holes):
    """Partition without bisecting disks, leaving one hole per rectangle."""
    if len(holes) <= 1:
        yield bounds, next(iter(holes), None)
        return
    for axis in (0, 1):
        ordered = sorted(holes, key=lambda h: h[0][axis])
        left = np.maximum.accumulate([p[axis] + r for p, r in ordered])
        right = np.minimum.accumulate([p[axis] - r for p, r in reversed(ordered)])[::-1]
        gap = right[1:] - left[:-1]
        i = int(gap.argmax()) + 1
        if gap[i - 1] > 0:
            low, high = bounds.copy(), bounds.copy()
            low[axis, 1] = high[axis, 0] = (left[i - 1] + right[i]) / 2
            yield from _tiles(low, ordered[:i])
            yield from _tiles(high, ordered[i:])
            return
    raise ValueError("wire apertures cannot be separated into rectangles")


def _samples(bounds, hole, rule):
    """Use log radius around a disk to resolve the near field of a line."""
    t, w = rule
    if hole is None:
        size = bounds[:, 1] - bounds[:, 0]
        u, v = bounds[:, :1] + size[:, None] * t
        yield np.stack(np.meshgrid(u, v), -1).reshape(-1, 2), size.prod() * np.outer(w, w).ravel()
        return
    center, radius = hole
    (x0, x1), (y0, y1) = bounds - center[:, None]
    corners = np.array([(x0, y0), (x1, y0), (x1, y1), (x0, y1), (x0, y0)])
    angles = np.unwrap(np.arctan2(*corners.T[::-1]))
    for k, edge in enumerate((y0, x1, y1, x0)):
        # Split wide sectors when two apertures have a narrow gap.
        width = angles[k + 1] - angles[k]
        pieces = int(np.ceil(width / (np.pi / 2)))
        for j in range(pieces):
            theta = angles[k] + width * (j + t) / pieces
            unit = np.stack((np.cos(theta), np.sin(theta)), 1)
            span = np.log(edge / (radius * unit[:, 1 - k % 2]))
            rho = radius * np.exp(np.outer(t, span))
            points = center + rho[..., None] * unit
            area = rho**2 * np.outer(w, span * w * width / pieces)
            yield points.reshape(-1, 2), area.ravel()


def faces(spans, center, half):
    bounds = np.column_stack((center - half, center + half))
    if not np.isfinite(bounds).all() or not (bounds[:, 0] < bounds[:, 1]).all():
        raise ValueError("expected positive, finite, resolvable box dimensions")
    for axis in range(3):
        plane = np.delete(bounds, axis, 0)
        for side, value in enumerate(bounds[axis]):
            holes = _piercings(spans, value, axis, plane)
            for tile, hole in _tiles(plane, holes):
                yield axis, 2 * side - 1, value, tile, hole


def outward(solution, tiles, order):
    x, w = np.polynomial.legendre.leggauss(order)
    rule = (x + 1) / 2, w / 2
    samples, areas = [], []
    for axis, sign, value, bounds, hole in tiles:
        for points, weights in _samples(bounds, hole, rule):
            samples.append(np.insert(points, axis, value, axis=1))
            areas.append(sign * weights[:, None] * np.eye(3)[axis])
    e, h = solution._near_fields(np.vstack(samples), exterior=True)
    watts = (np.cross(e, h.conj()).real * np.vstack(areas)).sum() / 2
    if not np.isfinite(watts):
        raise ArithmeticError("nonfinite integrated power")
    return float(watts)
