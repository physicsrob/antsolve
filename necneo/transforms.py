"""NEC-2 geometry transformations shared by the wire and patch expanders."""

from dataclasses import replace
import math

from .kernels.profile import NEC2


def axes(mask):
    """REFLC reflects Z, then Y, then X, doubling the current set per plane."""
    return tuple(i for i, flag in ((2, mask % 10), (1, mask // 10 % 10), (0, mask // 100)) if flag)


def multiplicity(card):
    count = card.ints[1]
    if card.code == "GX":
        return 2 ** len(axes(count))
    return count + 1 if card.code == "GM" else count


def rotation(card):
    """Return the rotation and point transformation for one GR or GM step."""
    if card.code == "GR":
        angle = NEC2.two_pi / card.ints[1]
        cosine, sine = math.cos(angle), math.sin(angle)

        def radial(v):
            x, y, z = v
            return x * cosine - y * sine, x * sine + y * cosine, z

        return radial, radial

    x, y, z = (v * NEC2.radians_per_degree for v in card.reals[:3])
    sx, sy, sz = map(math.sin, (x, y, z))
    cx, cy, cz = map(math.cos, (x, y, z))
    rows = (
        (cz * cy, cz * sy * sx - sz * cx, cz * sy * cx + sz * sx),
        (sz * cy, sz * sy * sx + cz * cx, sz * sy * cx - cz * sx),
        (-sy, cy * sx, cy * cx),
    )
    shift = card.reals[3:6]

    def rotate(v):
        return tuple(v[0] * a + v[1] * b + v[2] * c for a, b, c in rows)

    def position(v):
        return tuple(x + d for x, d in zip(rotate(v), shift, strict=True))

    return rotate, position


def _mirror(card, wires, first):
    """Report an invalid crossing before creating any overlapping copies."""
    from .program import DeckError

    increment, mask = card.ints
    for axis in axes(mask):

        def reflect(v):
            return tuple(-x if i == axis else x for i, x in enumerate(v))

        for wire in wires[first:]:
            a, b = wire.a[axis], wire.b[axis]
            step = (b - a) / wire.n
            for j in range(wire.n):
                end = a + step if j + 1 < wire.n else b
                if abs(a) + abs(end) <= 1e-5 or a * end < -1e-6:
                    raise DeckError(card, "wire in or crossing plane of symmetry")
                a = end
            tag = wire.tag + increment if wire.tag else 0
            wires.append(
                replace(wire, tag=tag, a=reflect(wire.a), b=reflect(wire.b), generated=True)
            )
        increment *= 2


def transform_wires(card, wires, saved, dialect, symmetry, cell):
    """Expand a GR/GX/GM on wires after GF. Return symmetry and cell segment count.

    Each generation starts from the previous one. GM starts at the first
    segment of its selected tag, clamped to the start of the new wires.
    """
    from .program import DeckError, Unsupported

    increment, count = card.ints
    if count < 0 or (card.code == "GR" and not count):
        raise DeckError(card, "invalid geometry transformation count")
    first = saved
    if card.code == "GM":
        tag = int(card.reals[6] + 0.5)
        if tag:
            index = next((i for i, w in enumerate(wires) if w.tag == tag), None)
            if index is None:
                raise DeckError(card, "GM starting tag not found")
            first = max(first, index)

    n = sum(w.n for w in wires)
    size = sum(w.n for w in wires[first:])
    if n + size * (multiplicity(card) - 1) > 4096:
        raise Unsupported(card, "wire expansion exceeds implementation limits")
    if card.code == "GX":
        _mirror(card, wires, first)
        symmetry = 2 if count % 10 else int(bool(count))
        cell = n
    else:
        _, position = rotation(card)
        if (
            card.code == "GR"
            and count > 1
            and any(not (w.a[0] or w.a[1] or w.b[0] or w.b[1]) for w in wires[first:])
        ):
            raise Unsupported(card, "rotation duplicates a wire on the z axis")
        # In MOVE only, January 1981 increments even tag zero. NEC2DX
        # preserves it. REFLC exempts tag zero in both versions.
        gm = card.code == "GM"
        generation = wires[first:]
        for _ in range(max(1, count) if gm else count - 1):
            generation = [
                replace(
                    w,
                    tag=w.tag + increment if w.tag or (gm and dialect == "fixed-bz") else 0,
                    a=position(w.a),
                    b=position(w.b),
                    generated=w.generated or bool(count),
                )
                for w in generation
            ]
            if count:
                wires.extend(generation)
            else:
                wires[first:] = generation
        if not gm:
            symmetry, cell = -1, n
        elif count or first:
            symmetry, cell = 0, 0
        elif (abs(card.reals[0]) + abs(card.reals[1])) * NEC2.radians_per_degree > 1e-10:
            symmetry *= 3
    for wire in wires[first:]:
        if not all(map(math.isfinite, (*wire.a, *wire.b))) or wire.a == wire.b:
            raise DeckError(card, "invalid transformed wire coordinates")
        if abs(wire.tag) > 2147483647:
            raise DeckError(card, "transformed tag overflow")
    return symmetry, cell
