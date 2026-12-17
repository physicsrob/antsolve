"""Adaptive quadrature of SOMNEC's six complex integrands along one contour."""

import warnings

_TOL = 1e-4
_MAX_STEPS = 131072
_MAX_SHANKS = 20


def _converged(coarse, fine):
    # TEST uses max(|Re|, |Im|) of the refined estimate as a common scale.
    for a, b in zip(coarse, fine):
        scale = max(abs(b.real), abs(b.imag))
        if scale >= 1e-37:
            diff = a - b
            if max(abs(diff.real), abs(diff.imag)) > _TOL * scale:
                return False
    return True


def add(a, b):
    return [x + y for x, y in zip(a, b)]


def romberg(sample, a, b, initial=2):
    """ROM1 on the segment a to b, with a shared adaptive step for all six terms."""
    delta = b - a
    pos = 0.0
    total = [0j] * 6
    steps = initial
    score = 0
    g1 = sample(a, delta)
    while pos < 1:
        width = min(1 / steps, 1 - pos)
        g3 = sample(a + delta * (pos + width * 0.5), delta)
        g5 = sample(a + delta * (pos + width), delta)
        while True:
            half = width * 0.5
            t00 = [(x + y) * half for x, y in zip(g1, g5)]
            t01 = [(x + width * y) * 0.5 for x, y in zip(t00, g3)]
            three = [(4 * y - x) / 3 for x, y in zip(t00, t01)]
            if _converged(t01, three):
                total = add(total, three)
                score += 2
                break
            g2 = sample(a + delta * (pos + width * 0.25), delta)
            g4 = sample(a + delta * (pos + width * 0.75), delta)
            t02 = [(x + half * (y + z)) * 0.5 for x, y, z in zip(t01, g2, g4)]
            t11 = [(4 * y - x) / 3 for x, y in zip(t01, t02)]
            five = [(16 * y - x) / 15 for x, y in zip(three, t11)]
            if _converged(t11, five):
                total = add(total, five)
                score += 1
                break
            score = 0
            if steps >= _MAX_STEPS:
                warnings.warn("SOMNEC ROM1 reached its subdivision limit", RuntimeWarning)
                total = add(total, five)
                score += 1
                break
            steps *= 2
            width = 1 / steps
            g5, g3 = g3, g2
        pos += width
        g1 = g5
        if score >= 4 and steps > initial:
            steps //= 2
            score = 1
    return total


def _transform(left, mid, right):
    result = []
    for a, b, c in zip(left, mid, right):
        d = a + c - 2 * b
        diff = b - a
        result.append(a - diff * diff / d if d else a)
    return result


def _norm(x):
    return abs(x.real) + abs(x.imag)


def _stable(columns):
    # GSHANK checks up to four consecutive columns. A reference magnitude
    # from the last estimate sets a floor for the smaller components.
    floor = 1e-3 * max(map(_norm, columns[-1][1])) * _TOL
    for first, second in columns[-4:]:
        for a, b in zip(first, second):
            if _norm(a - b) > max(_norm(b) * _TOL, floor):
                return False
    return True


def shanks(sample, start, step, seed, corner=None, next_step=None):
    """GSHANK integrates consecutive pairs of segments to infinity.

    A prescribed corner resets the sequence of transformed partial sums.
    The running *untransformed* integral carries over to the second path.
    """
    columns = []
    total = seed
    for _ in range(_MAX_SHANKS):
        middle = start + step
        if corner is not None and middle.real >= corner.real:
            total = add(total, romberg(sample, start, corner))
            return shanks(sample, corner, next_step, total)
        first = add(total, romberg(sample, start, middle))
        end = middle + step
        if corner is not None and end.real >= corner.real:
            total = add(first, romberg(sample, middle, corner))
            return shanks(sample, corner, next_step, total)
        total = second = add(first, romberg(sample, middle, end))
        start = end
        for i, (prev1, prev2) in enumerate(columns):
            columns[i] = first, second
            first, second = _transform(prev1, prev2, first), _transform(prev2, first, second)
        columns.append((first, second))
        if _stable(columns):
            break
    else:
        warnings.warn("SOMNEC GSHANK did not converge", RuntimeWarning)
    return [(a + b) * 0.5 for a, b in zip(first, second)]
