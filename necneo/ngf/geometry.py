"""Convert NEC-2 NGF geometry records to physical elements and back."""

from collections import Counter
from dataclasses import replace
import math

import numpy as np

from ..geometry import endpoints
from ..kernels import Geometry
from ..model import Wire
from ..surfaces import Patch


def _floats(*columns):
    return np.asarray(columns, dtype="<f8").tobytes()


def wire_records(model, scale, integers):
    """DATAGN center and direction followed by MAIN frequency scaling."""
    ends, _ = endpoints(model)
    rows = []
    for wire in model.wires:
        step = tuple((b - a) / wire.n for a, b in zip(wire.a, wire.b, strict=True))
        start = wire.a
        for j in range(wire.n):
            stop = (
                wire.b
                if j == wire.n - 1
                else tuple(a + d for a, d in zip(start, step, strict=True))
            )
            center = tuple((a + b) * 0.5 * scale for a, b in zip(start, stop, strict=True))
            dx, dy, dz = (b - a for a, b in zip(start, stop, strict=True))
            squared = dx * dx + dy * dy + dz * dz
            length = math.sqrt(squared)
            if length == 0:
                raise ValueError("zero length NGF segment")
            length = 0.5 * (squared / length + length)
            rows.append(
                (
                    *center,
                    length * scale,
                    wire.radius * scale,
                    dx / length,
                    dy / length,
                    min(1, max(-1, dz / length)),
                    ends[len(rows), -1],
                    ends[len(rows), 1],
                    wire.tag,
                )
            )
            start = stop
    x, y, z, lengths, r, a, b, c, first, last, tags = zip(*rows, strict=True)
    yield _floats(x, y, z)
    yield _floats(lengths, r, a)
    yield _floats(b, c)
    yield np.asarray((first, last), dtype=integers).tobytes()
    yield np.asarray(tags, dtype=integers).tobytes()


def patch_records(patches, scale):
    # Patch 1 is at LD. GFOUT goes from LD-M+1 to LD.
    p = patches[::-1]
    x, y, z = zip(*(v.center for v in p), strict=True)
    a, b, c = zip(*(v.t1 for v in p), strict=True)
    d, e, f = zip(*(v.t2 for v in p), strict=True)
    yield (np.asarray((x, y, z), dtype="<f8") * scale).tobytes()
    yield _floats(a, [v.area * (scale * scale) for v in p], b)
    yield _floats(c, [v.sign for v in p])
    yield _floats(d, e)
    yield _floats(f)


def _immutable(array):
    return np.frombuffer(array.tobytes(), dtype=array.dtype).reshape(array.shape)


def _unit(vector):
    if not np.allclose((vector * vector).sum(axis=1), 1, rtol=1e-8, atol=0):
        raise ValueError("invalid NGF direction cosine")


def read_patches(reader, m, wavelength):
    if not m:
        return ()
    center = reader.array("<f8", (3, m)).T * wavelength
    a, area, b = reader.array("<f8", (3, m))
    c, sign = reader.array("<f8", (2, m))
    d, e = reader.array("<f8", (2, m))
    f = reader.array("<f8", (m,))
    t1 = np.column_stack((a, b, c))
    t2 = np.column_stack((d, e, f))
    _unit(t1)
    _unit(t2)
    area = area * wavelength * wavelength
    if (
        not np.isfinite(center).all()
        or not np.isfinite(area).all()
        or np.any(area <= 0)
        or np.any(abs(sign) != 1)
        or np.any(abs((t1 * t2).sum(axis=1)) > 1e-8)
    ):
        raise ValueError("invalid NGF surface")
    return tuple(
        Patch(tuple(center[i]), tuple(t1[i]), tuple(t2[i]), float(area[i]), float(sign[i]))
        for i in reversed(range(m))
    )


def read_wires(reader, n, wavelength, integers):
    if n:
        center = reader.array("<f8", (3, n)).T
        length, radius, a = reader.array("<f8", (3, n))
        b, c = reader.array("<f8", (2, n))
        links = reader.array(integers, (2, n))
        tags = reader.array(integers, (n,))
        direction = _immutable(np.column_stack((a, b, c)))
        _unit(direction)
        if not np.isfinite((length, radius)).all() or np.any(length <= 0) or np.any(radius <= 0):
            raise ValueError("invalid NGF wire dimensions")
    else:
        center = direction = np.frombuffer(b"", dtype="<f8").reshape(0, 3)
        length = radius = np.frombuffer(b"", dtype="<f8")
        links, tags = ((), ()), ()
    geometry = Geometry(center, direction, length, radius, wavelength)
    # Keep this order for GF 1's printed endpoints, including near-zero
    # coordinates. Connectivity reconciliation only affects the solve.
    midpoint = center * wavelength
    delta = direction * (length * 0.5 * wavelength)[:, None]
    beginnings, endings, radii = midpoint - delta, midpoint + delta, radius * wavelength
    if not all(np.isfinite(x).all() for x in (beginnings, endings, radii)) or np.any(radii <= 0):
        raise ValueError("invalid NGF wire data")
    wires = tuple(
        Wire(int(tag), 1, tuple(beginnings[i]), tuple(endings[i]), float(radii[i]))
        for i, tag in enumerate(tags)
    )
    return geometry, wires, links


def joined(segments, links, patches):
    """Restore exact joins lost to rounding of center/direction/length records."""
    points = {(i, s): p for i, w in enumerate(segments) for s, p in ((-1, w.a), (1, w.b))}
    contacts = []
    following = {}
    n = len(segments)
    for side, icons in zip((-1, 1), links, strict=True):
        for i, raw in enumerate(icons):
            icon = int(raw)
            if not icon:
                continue
            if icon > 10000:
                child = icon - 10000
                if child + 3 > len(patches):
                    raise ValueError("NGF patch contact out of range")
                contacts.append((i + 1, side, child))
            elif icon == i + 1:
                x, y, z = points[i, side]
                if abs(z) > 1e-10 * max(1, abs(x), abs(y)):
                    raise ValueError("invalid NGF ground contact")
                points[i, side] = (x, y, 0.0)
            elif abs(icon) <= n and abs(icon) != i + 1:
                following[i, side] = abs(icon) - 1, -side if icon > 0 else side
            else:
                raise ValueError("NGF wire contact out of range")
    # Each signed ICON list at a node is a single directed cycle.
    while following:
        first = key = next(iter(following))
        group = []
        while True:
            if key not in following or len(group) >= 30:
                raise ValueError("invalid or oversized NGF junction")
            group.append(key)
            key = following.pop(key)
            if key == first:
                break
        coords = [points[k] for k in group]
        reference = coords[0]
        tol = 1e-11 * max(1.0, *map(abs, reference))
        if any(math.dist(q, reference) > tol for q in coords):
            raise ValueError("NGF junction endpoints disagree")
        point = tuple(math.fsum(axis) / len(coords) for axis in zip(*coords, strict=True))
        for key in group:
            points[key] = point
    if any(v > 30 for v in Counter(points.values()).values()):
        raise ValueError("oversized NGF junction")
    wires = tuple(replace(w, a=points[i, -1], b=points[i, 1]) for i, w in enumerate(segments))
    if any(w.a == w.b for w in wires):
        raise ValueError("degenerate NGF wire")
    return wires, tuple(sorted(contacts, key=lambda t: t[2]))
