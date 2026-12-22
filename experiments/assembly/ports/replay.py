"""Verify the saved three-port study without Antsolve, NumPy or PyTorch."""

import json
from math import sqrt
from pathlib import Path

INDICES = range(3)


def vector(data):
    if len(data) != 3:
        raise ValueError("expected three ports")
    return [complex(*z) for z in data]


def matrix(data):
    if len(data) != 3:
        raise ValueError("expected three ports")
    return [vector(row) for row in data]


def build(entry):
    return [[entry(i, j) for j in INDICES] for i in INDICES]


def norm(x):
    return sqrt(sum(abs(z) ** 2 for z in x))


def apply(a, x):
    return [sum(row[j] * x[j] for j in INDICES) for row in a]


def watts(a, x):
    return sum(v.conjugate() * i for v, i in zip(x, apply(a, x), strict=True)).real / 2


def positive(a):
    """Check Hermitian positive definiteness by successive Schur complements."""
    if any(abs(a[i][j] - a[j][i].conjugate()) > 1e-16 for i in INDICES for j in INDICES):
        return False
    while a:
        pivot = a[0][0].real
        if not pivot > 0:
            return False
        a = [
            [x - row[0] * y / pivot for x, y in zip(row[1:], a[0][1:], strict=True)]
            for row in a[1:]
        ]
    return True


def within(reference, difference, budget):
    return all(
        positive(build(lambda i, j: budget * reference[i][j] + sign * difference[i][j]))
        for sign in (1, -1)
    )


def check(ok, description):
    if not ok:
        raise ArithmeticError(description)


def check_extreme(g, difference, reported):
    """Bracket the saved extremum using definiteness, without an eigensolver."""
    tol = max(1e-16, abs(reported) * 1e-7)
    check(reported >= 0 and within(g, difference, reported + tol), "underestimated discrepancy")
    if reported > tol:
        check(not within(g, difference, reported - tol), "overestimated discrepancy")


def verify(data):
    y, direct, r, r0 = [matrix(data[key]) for key in ("Y", "Y_direct", "R", "R_low")]
    q = matrix(data["heat"][0]) if data["heat"] else build(lambda i, j: 0)
    q0 = matrix(data["heat_low"][0]) if data["heat_low"] else q
    g = build(lambda i, j: (y[i][j] + y[j][i].conjugate()) / 2)
    scale = norm(sum(y, []))
    for a in (direct, build(lambda i, j: y[j][i])):
        check(norm([a[i][j] - y[i][j] for i in INDICES for j in INDICES]) < 1e-9 * scale, "matrix")
    check(positive(build(lambda i, j: g[i][j] - 2e-13 * (i == j))), "weak port work")
    for a in (q, r):
        check(positive(build(lambda i, j: a[i][j] + 2e-13 * (i == j))), "passivity")
    difference = build(lambda i, j: r[i][j] + q[i][j] - g[i][j])
    check(within(g, difference, 0.001), "all-drive balance")
    check_extreme(g, difference, data["balance"])
    check(within(g, build(lambda i, j: r[i][j] - r0[i][j]), 0.0005), "radiation refinement")
    dq = build(lambda i, j: q[i][j] - q0[i][j])
    check(within(g, dq, 0.0005), "flux refinement")
    check(within(build(lambda i, j: q[i][j] + 2e-9 * (i == j)), dq, 0.0025), "heat refinement")
    missing = build(lambda i, j: (i == j) * r[i][j] + q[i][j] - g[i][j])
    check(not within(g, missing, 0.001), "missing interference went undetected")
    check_extreme(g, missing, data["incoherent"])
    bad = build(lambda i, j: g[i][j])
    bad[0][1] = bad[1][0] = 2 * sqrt((g[0][0] * g[1][1]).real)
    check(not positive(bad), "negative mode went undetected")
    for name in ("weak", "mixed"):
        row = data[name]
        v, current = vector(row["voltage"]), vector(row["current_A"])
        check(abs(norm(v) - 1) < 1e-12, "voltage normalization")
        error = norm([x - y for x, y in zip(apply(y, v), current, strict=True)])
        check(error < 1e-9 * norm(current), "currents")
        power = row["accepted_W"]
        check(len(row["heat_W"]) == len(data["heat"]), "direct heat count")
        heat = sum(row["heat_W"])
        check(abs(watts(g, v) - power) < 1e-9 * power, "accepted power")
        check(abs(power - row["radiated_W"] - heat) < 0.001 * power, "direct balance")
        check(abs(watts(r, v) - row["radiated_W"]) < 0.001 * power, "radiation")
        check(abs(watts(q, v) - heat) < 0.01 * max(abs(watts(q, v)), 1e-9), "heat")
        if name == "weak":
            # A Rayleigh quotient at most 1 part in 10^9 above the true minimum.
            check(
                positive(build(lambda i, j: g[i][j] - 2 * (1 - 1e-9) * power * (i == j))),
                "weak drive",
            )
        else:
            requested = (1, 0.7j, -0.4 + 0.2j)
            check(
                norm([x * norm(requested) - z for x, z in zip(v, requested, strict=True)]) < 1e-12,
                "complex drive",
            )


if __name__ == "__main__":
    results = json.loads(Path(__file__).with_name("strips.json").read_text())
    for key, heat_count in (("bare", 0), ("cube", 1)):
        check(
            len(results[key]["heat"]) == len(results[key]["heat_low"]) == heat_count, "heat count"
        )
        verify(results[key])
        print(key, "passed")
