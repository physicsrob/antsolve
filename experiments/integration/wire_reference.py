"""Independent reference for research/galerkin-wire-integrals.md.

Use NumPy only. Integrate the dyadic field directly and independently integrate
by parts on both coordinates, including the four endpoint charges. Compute a
source rotation derivative under both integrals with geometry held fixed while
setting quadrature weights. Dimensions in radians.
"""

from functools import lru_cache
from pathlib import Path
import json
import numpy as np

real = np.longdouble
complex_t = np.clongdouble


def vec(x):
    return np.asarray(x, dtype=real)


def norm(x):
    return np.sqrt(x @ x)


def basis(s):
    return np.stack((np.ones_like(s), np.sin(s), -2 * np.sin(s / 2) ** 2), -1)


def dbasis(s):
    return np.stack((np.zeros_like(s), np.cos(s), -np.sin(s)), -1)


@lru_cache(None)
def gauss(n):
    x = vec(np.polynomial.legendre.leggauss(n)[0])
    for _ in range(4):
        u, v = np.ones_like(x), x
        for k in range(2, n + 1):
            u, v = v, ((2 * k - 1) * x * v - (k - 1) * u) / k
        deriv = n * (u - x * v) / (1 - x * x)
        x -= v / deriv
    w = 2 / ((1 - x * x) * deriv**2)
    return x, w


def panel(edges, n):
    h = np.diff(edges) / 2
    m = edges[:-1] + h
    x, w = gauss(n)
    return (m[:, None] + h[:, None] * x).ravel(), (h[:, None] * w).ravel()


def outer(c, u, v, S, T, a, n):
    # Put resolution near either endpoint and the closest approach of the supporting lines.
    edges = {-S, S}

    def add(x, width):
        if -S < x < S:
            edges.add(x)
        while width < S + abs(x):
            for y in (x - width, x + width):
                if -S < y < S:
                    edges.add(y)
            width *= 3

    for t in (-T, T):
        offset = c - t * v
        center = -u @ offset
        add(center, np.hypot(a, norm(offset + center * u)))
    perp = u - (u @ v) * v
    base = c - (v @ c) * v
    if norm(perp) > 1e-12:
        x = -(perp @ base) / (perp @ perp)
        add(x, np.hypot(a, norm(base + x * perp)) / norm(perp))
    return panel(vec(sorted(edges)), n)


def integral(case, n):
    c, u, v, w = map(vec, (case["delta"], case["u"], case["v"], case["w"]))
    S, T, a = map(real, (case["S"], case["T"], case["a"]))
    assert max(abs(norm(x) - 1) for x in (u, v, w)) < 1e-14 and abs(v @ w) < 1e-14
    p, dp = u @ v, u @ w
    sn, sw = outer(c, u, v, S, T, a, n)
    s = np.r_[sn, -S, S]
    ds = np.r_[sw, real(0), real(0)]
    fs = basis(s) * ds[:, None]
    dfs = dbasis(s) * ds[:, None]
    dfs[-2] = basis(-S)
    dfs[-1] = -basis(S)
    strong = np.zeros((2, 3, 3), dtype=complex_t)
    weak = np.zeros_like(strong)
    for i, si in enumerate(s):
        start = c + si * u
        t0 = v @ start
        rho = np.hypot(a, norm(start - t0 * v))
        lo, hi = np.arcsinh((-T - t0) / rho), np.arcsinh((T - t0) / rho)
        y, dy = panel(np.linspace(lo, hi, max(1, int(np.ceil(hi - lo))) + 1, dtype=real), n)
        t = np.r_[t0 + rho * np.sinh(y), -T, T]
        dt = np.r_[rho * np.cosh(y) * dy, real(0), real(0)]
        ft = basis(t) * dt[:, None]
        dft = dbasis(t) * dt[:, None]
        dft[-2] = basis(-T)
        dft[-1] = -basis(T)
        d = start - t[:, None] * v
        r = np.sqrt(a * a + (d * d).sum(-1))
        z, b, h = d @ u, d @ v, d @ w
        dr = -t * h / r
        wave = np.exp(-1j * r)
        G = wave / r
        dG = -(1j + 1 / r) * dr * G
        # Integrated by parts. All endpoint and corner terms are retained.
        weak[0] += np.outer(fs[i], p * (G @ ft)) - np.outer(dfs[i], G @ dft)
        weak[1] += np.outer(fs[i], (dp * G + p * dG) @ ft) - np.outer(dfs[i], dG @ dft)
        # Direct dyadic field and its angular derivative.
        A = wave * (1 / r - 1j / r**2 - 1 / r**3)
        B = wave * (3 / r**5 + 3j / r**4 - 1 / r**3)
        Ar = wave * (-1j / r - 2 / r**2 + 3j / r**3 + 3 / r**4)
        Br = wave * (-15 / r**6 - 15j / r**5 + 6 / r**4 + 1j / r**3)
        strong[0] += np.outer(fs[i], (p * A + z * b * B) @ ft)
        strong[1] += np.outer(
            fs[i], (dp * A + (z * h - t * dp * b) * B + dr * (p * Ar + z * b * Br)) @ ft
        )
    return weak, strong


def cases():
    def fixture(label, delta, angle, S=0.25, T=0.19, a=0.01):
        return dict(
            label=label,
            delta=delta,
            S=S,
            T=T,
            a=a,
            u=[0, 0, 1],
            v=[float(np.sin(angle)), 0.0, float(np.cos(angle))],
            w=[float(np.cos(angle)), 0.0, -float(np.sin(angle))],
        )

    x = fixture("brief", [0.09, 0.08, -0.04], 0)
    x.update(v=[0.6, 0.0, 0.8], w=[0.8, 0.0, -0.6])
    yield x
    scale = 6.283185308 * 7.1 / 299.8
    for angle, label in [
        (0, "parallel"),
        (-0.00001, "tilt-minus"),
        (0.00001, "tilt-plus"),
        (0.003, "tilted"),
    ]:
        yield fixture(label, [-0.01 * scale, 0.0, -0.7 * scale], angle, scale, scale, 0.001 * scale)
    b = fixture("antiparallel", [-0.01 * scale, 0.0, -0.7 * scale], 0, scale, scale, 0.001 * scale)
    b.update(v=[0.0, 0.0, -1.0], w=[-1.0, 0.0, 0.0])
    yield b
    yield fixture("self", [0, 0, 0], 0, scale, scale, 0.001 * scale)
    orthogonal = fixture("touching-90", [-0.19, 0.0, -0.25], 0, a=0.0002)
    orthogonal.update(v=[1.0, 0.0, 0.0], w=[0.0, 0.0, -1.0])
    yield orthogonal
    angled = fixture("touching-angled", [-0.15, 0.0, -0.45], 0, T=0.25, a=0.0002)
    angled.update(v=[0.6, 0.0, 0.8], w=[0.8, 0.0, -0.6])
    yield angled
    yield fixture("near-skew", [0.025, 0.0003, 0.01], 0.45, a=0.0002)
    yield fixture("short-drive", [0, 0, 0], 0, S=0.00744, T=0.00744, a=0.000149)
    yield fixture("far", [27.2, 0, 0.23], 0, S=0.08, T=0.067, a=0.018)


def pack(a):
    return np.stack((a.real, a.imag), axis=-1).astype(float).tolist()


def evaluate():
    if np.finfo(real).nmant < 63:
        raise RuntimeError("Regeneration needs extended precision. Use the supplied JSON here.")
    out = []
    for case in cases():
        results = []
        for n in (12, 20, 32):
            weak, strong = integral(case, n)
            results.append((weak, strong))
        w, s = results[-1]
        errs = [
            np.max(np.abs(other - w), axis=(1, 2)) for other in [results[0][0], results[1][0], s]
        ]
        discrepancy = np.maximum(errs[1], errs[2])
        if not np.isfinite(discrepancy).all() or discrepancy[0] > 2e-10 or discrepancy[1] > 5e-9:
            raise ArithmeticError((case["label"], discrepancy))
        if np.any(errs[1] > 1e-11):
            raise ArithmeticError((case["label"], errs[1]))
        print(
            case["label"],
            len(out) + 1,
            "M00",
            complex(w[0, 0, 0]),
            "deriv",
            complex(w[1, 0, 0]),
            "d12,d20,direct",
            np.array(errs, dtype=float).tolist(),
            flush=True,
        )
        out.append(
            dict(
                **case,
                M=pack(w[0]),
                dM=pack(w[1]),
                check_abs_max=discrepancy.astype(float).tolist(),
            )
        )
    Path(__file__).with_suffix(".json").write_text(
        json.dumps(
            dict(precision_bits=int(np.finfo(real).nmant) + 1, cases=out), indent=2, allow_nan=False
        )
        + "\n"
    )


if __name__ == "__main__":
    evaluate()
