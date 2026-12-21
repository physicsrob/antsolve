"""Can any scale and passive series R,L and shunt C pass every graph box?"""

from functools import lru_cache
from math import pi

from ..delta.compare import readings
from ..delta.curves import MHZ, RESOLUTION
from ..eight.check import HERE, PLOT, predictions

W = 2 * pi * MHZ * 1e-3  # rad/ns per unit of x
BOX = ((0.9, 1.1), (0.0, 25.0), (0.0, 10.0))
GUARD = 1e-8


def ascending(curve, low, high):
    """Verify increasing R and X from the extrema of each quadratic derivative."""
    curve._cell(low)
    curve._cell(high)
    for i, x in enumerate(curve.x[:-1]):
        u, v = max(low, x) - x, min(high, curve.x[i + 1]) - x
        if u >= v:
            continue
        a, b, c, _ = curve._cubic(i)
        for part in ("real", "imag"):
            p, q, r = (getattr(z, part) for z in (3 * a, 2 * b, c))
            samples = [u, v]
            if p > 0:
                samples.append(max(u, min(v, -q / (2 * p))))
            if not min((p * h + q) * h + r for h in samples) > 1e-6:
                raise ArithmeticError(f"nonmonotone {part} at {x}")


def clip(value, a, b):
    return max(a, min(b, value))


def ratio(r, x):
    return 1000 * r / (r * r + x * x)


def envelope(real, r, t, a, b):
    """Enclose Re or Im of 1000/(R+iX), R in [r,t] and X in [a,b]."""
    if not 0 < r <= t or a > b:
        raise ValueError("bad impedance box")
    if real:
        near = abs(clip(0, a, b))
        far = max(abs(a), abs(b))
        return min(ratio(r, far), ratio(t, far)), ratio(clip(near, r, t), near)
    if b <= 0:
        lo = min(ratio(-b, t), ratio(-a, t))
    else:
        lo = -ratio(clip(r, a, b), r)
    if a >= 0:
        hi = -min(ratio(b, t), ratio(a, t))
    else:
        hi = -ratio(clip(-r, a, b), r)
    return lo, hi


def screen(curve, data, pad=RESOLUTION, budget=50000):
    low = min(x - dx for _, x, _, dx, _ in data) * BOX[0][0]
    high = max(x + dx for _, x, _, dx, _ in data) * BOX[0][1]
    ascending(curve, low, high)

    @lru_cache(maxsize=50000)
    def z(x):
        return 1000 / curve(x)

    @lru_cache(maxsize=10000)
    def spans(n, x, dx, scale):
        parts = []
        for j in range(n):
            u = x - dx + 2 * dx * j / n
            v = x - dx + 2 * dx * (j + 1) / n
            parts.append((z(u * scale[0]), z(v * scale[1]), u * W, v * W))
        return parts

    def possible(box, n):
        scale, (r1, r2), (l1, l2) = box
        cmin, cmax = 0, 2
        for part, x, y, dx, dy in data:
            start, end = float("inf"), -float("inf")
            atol = dy + pad + GUARD
            for left, right, w1, w2 in spans(n, x, dx, scale):
                a, b = envelope(
                    part == "G",
                    left.real + r1 - GUARD,
                    right.real + r2 + GUARD,
                    left.imag + w1 * l1 - GUARD,
                    right.imag + w2 * l2 + GUARD,
                )
                if part == "G":
                    if a <= y + atol and b >= y - atol:
                        start, end = cmin, cmax
                        break
                else:
                    # With C nonnegative and rad/ns, w*C adds mS.
                    start = min(start, (y - atol - b) / w2)
                    end = max(end, (y + atol - a) / w1)
            cmin, cmax = max(cmin, start), min(cmax, end)
            if cmax < cmin:
                return None
        return cmin, cmax

    pending = [(BOX, 0)]
    count = 0
    deepest = 0
    while pending:
        box, depth = pending.pop()
        count += 1
        deepest = max(deepest, depth)
        if count > budget:
            raise RuntimeError("subdivision budget exhausted")
        result = possible(box, 1 if depth < 12 else 6 if depth < 24 else 42)
        if result is None:
            continue
        if depth >= 36:
            return count, depth, (box, result)
        # Compare scale in ohms via the resonance slope.
        axis = max(range(3), key=lambda i: (box[i][1] - box[i][0]) * (950, 1, 4)[i])
        a, b = box[axis]
        mid = (a + b) / 2
        for interval in ((a, mid), (mid, b)):
            pending.append((box[:axis] + (interval,) + box[axis + 1 :], depth + 1))
    return count, deepest, None


def value(curve, x, s, r, inductance, c):
    return 1000 / (1000 / curve(s * x) + r + 1j * W * x * inductance) + 1j * W * x * c


# A feasible point found by constrained minimax fitting, checked by direct
# substitution below. The independent coordinates stay inside their boxes.
WITNESS = (0.982179618, 5.7981515, 0.0, 0.12355998)
OFFSETS = (
    -1.0,
    -0.82,
    -0.24,
    -0.16,
    1.0,
    0.90,
    0.58,
    1.0,
    0.42,
    0.78,
    1.0,
    1.0,
    -1.0,
    -1.0,
    -0.78,
    -0.54,
    -1.0,
    0.2811273,
    0.288513,
    0.12,
    -1.0,
    1.0,
    -0.62,
    -0.24,
    -1.0,
)


def witness(curve, data):
    for v, (a, b) in zip(WITNESS, (*BOX, (0, 2)), strict=True):
        if not a <= v <= b:
            raise ValueError("invalid witness parameters")
    required = []
    for row, delta in zip(data, OFFSETS, strict=True):
        part, x, y, dx, dy = row
        if not abs(delta) <= 1:
            raise ArithmeticError("outside horizontal ink bounds")
        z = value(curve, x + dx * delta, *WITNESS)
        required.append(abs((z.real if part == "G" else z.imag) - y) - dy)
    return max(required)


def main():
    _, inch, _ = predictions(HERE / "predictions.csv")
    data = readings(PLOT)["measurement"]
    data = [r for r in data if 0.30 <= r[1] <= 0.59]
    five = (0.455, 0.45633, 0.40691, 0.47604, 0.30463)
    for subset, pad in ((five, 0.10), (five + (0.41672, 0.42909), 0.125)):
        selected = [r for r in data if r[1] in subset]
        if len(selected) != len(subset):
            raise ArithmeticError("graph points changed")
        count, depth, unresolved = screen(inch, selected, pad)
        if unresolved is not None:
            raise ArithmeticError(f"unresolved portion of parameter space {unresolved}")
        print(
            f"{len(selected)} graph readings exclude all {count} tested boxes "
            f"at depth up to {depth} with {pad:g} mS beyond graph allowances"
        )
    high = witness(inch, data)
    if not 0.125 < high < 0.147:
        raise ArithmeticError("witness disagrees with enclosure or lost accuracy")
    print(
        f"Relaxation needed above graph allowances for {len(data)} points "
        f"exceeds 0.125 and is at most {high:.7f} mS (rounded)"
    )


if __name__ == "__main__":
    main()
