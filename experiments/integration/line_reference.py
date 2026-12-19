"""Cross-check the supplied NumPy evaluator. Use the NumPy/SciPy environment."""

from argparse import ArgumentParser
import csv
from dataclasses import asdict
from decimal import Decimal, localcontext
import json
import sys

import numpy as np

from research.wire_integrals import interaction as original

from .line_data import AXES, LIMIT, SUPPLIED, independent, suites

ORDERS = (8, 12, 18, 26, 38, 56, 80)


SIDE = np.array([-1.0, 1.0])


def _corners(d, u, v, s, t):
    """Keep the four short displacements accurate even on Python without fma."""

    def distance(z, x, a, y, b):
        if original.fma is not None:
            return original.corner_difference(z, x, a, -y, b)
        with localcontext() as ctx:
            ctx.prec = 80
            z, x, a, y, b = map(Decimal.from_float, map(float, (z, x, a, y, b)))
            return float(z + x * a - y * b)

    return np.array(
        [[[distance(z, x, a, y, b) for z, a, b in zip(d, u, v, strict=True)] for y in t] for x in s]
    )


def _boundary(u, v, s, T, a, sep, dsep, dv, da, n):
    """The two receiver edges, their variations and the moving-limit derivative."""
    t = T * SIDE
    r = np.sqrt(np.sum(sep**2, axis=2) + a * a)
    x = -(sep @ v)
    i, j = np.arange(2), r.argmin(axis=1)
    near = sep[i, j]
    change = dsep[:, i, j]
    p = t[j] - x[i, j]
    dp = change @ v + dv @ near.T
    perp = np.cross(near, v)
    b2 = np.sum(perp**2, axis=1) + a * a
    dperp = np.cross(change, v) + np.cross(near, dv[:, None, :])
    dl = (a * da[:, None] + (perp * dperp).sum(-1)) / b2
    J = original.lines(p, np.sqrt(b2), T, n)[0]
    f = original.basis(s)[0]
    g, dg, ddg = original.basis(t)
    wave = np.exp(-1j * r)
    G = wave / r

    # The edge contains only J_{g'}. Its partials use endpoint distances
    # computed above, including the small residuals at rotated contacts.
    P = original.prime(J)
    Pp = original.prime(P) - (G * SIDE) @ dg
    Pl = (-x * G * SIDE) @ dg + 1j * (wave * SIDE) @ ddg
    dP = Pp * dp[..., None] + Pl * dl[..., None]
    ends = f.T * SIDE

    # Leibniz's rule needs the full source field at both tips, with a
    # positive sign at each moving limit. Use the source-first identity.
    c = u @ v
    ell = perp @ np.cross(u, v) / b2
    Gs = -(1 + 1j * r) * G / r**2 * (sep @ u)
    field = (c * J[:, :1]) * np.array([1.0, 0.0, -1.0])
    field += ell[:, None] * Pl - (Gs * SIDE) @ g - (c * G * SIDE) @ dg
    return ends @ P, ends @ dP, f.T @ field


def evaluate(pair, n):
    """Sample only the area integral. Evaluate all four edges as line moments."""
    d, u, v, S, T, a = pair.delta, pair.u, pair.v, pair.S, pair.T, pair.a
    # Match original.PARAMETERS. The two length slots are filled below.
    axes = np.eye(12)
    dd, da = axes[:, :3], axes[:, 5]
    du, dv = np.cross(axes[:, 6:9], u), np.cross(axes[:, 9:], v)
    dc = du @ v + dv @ u
    cuts = original.panels(
        S, [(d - T * v, u, a), (d + T * v, u, a), (np.cross(d, v), np.cross(u, v), a)]
    )
    nodes, weights = original.nodes(cuts, n)
    z = d + nodes[:, None] * u
    dz = dd[:, None] + nodes[:, None] * du[:, None]
    p = z @ v
    dp = dz @ v + dv @ z.T
    perp = np.cross(z, v)
    b2 = a * a + (perp**2).sum(1)
    dperp = np.cross(dz, v) + np.cross(z, dv[:, None, :])
    dl = (a * da[:, None] + (perp * dperp).sum(-1)) / b2
    J, Jp, Jl, _ = original.lines(p, np.sqrt(b2), T, n)
    dJ = Jp * dp[..., None] + Jl * dl[..., None]
    f, df, _ = original.basis(nodes)
    A, B = f.T * weights, df.T * weights
    m = (u @ v) * (A @ J) - B @ original.prime(J)
    j = (u @ v) * (A @ dJ) + dc[:, None, None] * (A @ J)
    j -= B @ original.prime(dJ.reshape(-1, 3)).reshape(dJ.shape)

    s, t = SIDE * S, SIDE * T
    sep = _corners(d, u, v, s, t)
    dsep = (
        dd[:, None, None, :]
        + du[:, None, None, :] * s[None, :, None, None]
        - dv[:, None, None, :] * t[None, None, :, None]
    )
    left, dleft, dS = _boundary(u, v, s, T, a, sep, dsep, dv, da, n)
    right, dright, dT = _boundary(
        v, u, t, S, a, -sep.swapaxes(0, 1), -dsep.swapaxes(1, 2), du, da, n
    )
    r = np.sqrt((sep**2).sum(-1) + a * a)
    G = np.exp(-1j * r) / r
    dG = -(1 + 1j * r) * G / r**2 * ((sep * dsep).sum(-1) + a * da[:, None, None])
    F = original.basis(s)[0] * SIDE[:, None]
    H = original.basis(t)[0] * SIDE[:, None]
    m += left + right.T - F.T @ G @ H
    j += dleft + dright.swapaxes(-2, -1) - F.T @ dG @ H
    j[3], j[4] = dS, dT.T
    if np.all(d == 0):
        # Simultaneous inversion s,t -> -s,-t. Displacements alone
        # differentiate the odd part of the translated kernel.
        sign = np.array([1, -1, 1])
        odd = sign[:, None] * sign[None, :] < 0
        m[odd] = 0
        j[:3, ~odd] = 0
        j[3:, odd] = 0
    return m, j


def converged(pair, atol=2e-12, rtol=2e-12, orders=ORDERS):
    """Keep the supplied two-successive-changes test and return convention."""
    prev = None
    small = False
    for n in orders:
        m, j = evaluate(pair, n)
        current = np.concatenate((m[None], j))
        if prev is not None:
            delta = abs(current - prev)
            passed = np.all(delta <= atol + rtol * abs(current))
            if passed and small:
                return m, j, delta, n
            small = passed
        prev = current
    raise ArithmeticError("values or derivatives failed the requested refinement test")


def report(suites):
    order = [original.PARAMETERS.index(k.replace("r", "u").replace("s", "v")) for k in AXES[1:]]
    output = csv.writer(sys.stdout, lineterminator="\n")
    output.writerow(
        [
            "suite",
            "case",
            "method",
            "converged",
            "order",
            "value_abs",
            "derivative_abs",
            "scaled",
            "misses",
            "length_scaled",
        ]
    )
    for name, (cases, refs) in suites:
        for (key, p), ref in zip(cases.items(), refs, strict=True):
            pair = original.Pair(**p)
            for label, method in (("supplied", original.converged), ("edges", converged)):
                success = True
                try:
                    m, j, _, n = method(pair)
                except ArithmeticError as exc:
                    if label != "supplied" or "refinement test" not in str(exc):
                        raise
                    # Record a failed adaptive check. Compare the final order
                    # separately, without claiming the adaptive rule passed.
                    success = False
                    n = ORDERS[-1]
                    m, j = original.evaluate(pair, n)
                err = abs(np.concatenate((m[None], j[order])) - ref)
                scaled = err / (1 + abs(ref))
                if not np.isfinite(scaled).all() or (label == "edges" and scaled.max() > LIMIT):
                    raise ArithmeticError((name, key, label))
                lengths = scaled[[AXES.index("S"), AXES.index("T")]]
                output.writerow(
                    [
                        name,
                        key,
                        label,
                        success,
                        n,
                        float(err[0].max()),
                        float(err[1:].max()),
                        float(scaled.max()),
                        int((scaled > LIMIT).sum()),
                        float(lengths.max()),
                    ]
                )


def inputs():
    """Export the geometry only. The supplied verifier uses local imports."""
    sys.path.insert(0, str(SUPPLIED))
    try:
        from verify import fixtures

        cases = {label: asdict(p) for label, p in fixtures()}
    finally:
        sys.path.pop(0)
    print("{")
    print(
        ",\n".join(
            "  " + json.dumps(k) + ": " + json.dumps(v, default=lambda x: x.tolist())
            for k, v in cases.items()
        )
    )
    print("}")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--inputs", action="store_true", help="export the 11 fixture geometries")
    mode.add_argument(
        "--pairs", action="store_true", help="check the pair geometries from standard input"
    )
    args = parser.parse_args()
    if args.inputs:
        inputs()
    elif args.pairs:
        cases = json.load(sys.stdin)
        report([("decks", (cases, independent(cases)[0]))])
    else:
        report(suites())
