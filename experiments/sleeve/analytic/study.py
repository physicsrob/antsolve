"""Check the straight-tube reference by changing integration order and mesh."""

import argparse

import numpy as np
from scipy.integrate import quad_vec

from .reference import gram


def _axial(length, r, s, dr, ds, m):
    """Equal-interval moments and slopes, with both axial integrals done first."""

    def evaluate(t):
        theta = np.pi * t**4
        v = np.sin(theta / 2) ** 2
        c = np.sqrt((r - s) ** 2 + 4 * r * s * v)
        dc = s * ((r - s) * (dr - ds) + 2 * (s * dr + r * ds) * v) / c**2
        h = np.arcsinh(length / c)
        u = length / (np.hypot(length, c) + c)
        constant = np.array([h - u, -u * dc])
        linear = np.array([(h - 2 * u - u**3 / 3) / 3, -(u**3) * dc / 3])
        modes = np.cos(theta * np.arange(m + 1))
        modes[1:] /= 2
        values = np.column_stack((constant[:, None] * modes, linear))
        return (2 * length / np.pi) * t**3 * values

    # Integrate energy and s times its derivative on a common length scale.
    moments = quad_vec(evaluate, 0, 1, epsabs=1e-30, epsrel=2e-13)[0]
    moments[1] /= s
    return moments


def _reference(a, b, lengths, m, order):
    return np.stack([gram(a, b, lengths, m, order=order, derivative=d) for d in (False, True)])


def _subdivide(a, b, lengths, m):
    """Restrict each original shape to the two children, including the slope."""
    p = 2 * m + 2
    child = np.tile(np.eye(p), (2, 1))
    child[0, -1], child[p - 1, -1] = 0.75, 0.25
    child[p, -1], child[-1, -1] = -0.25, 0.75
    lift = np.kron(np.eye(2 * len(lengths)), child)
    fine = np.outer(lengths, [0.25, 0.75]).ravel()
    return lift.T @ _reference(a, b, fine, m, 32) @ lift


def _cartesian(a, b, m):
    """Direct four-variable quadrature on separated panels, including mixed modes."""
    lengths = a * np.array([0.4, 1.5, 0.9])
    target = _reference(a, b, lengths, m, 32)
    scale = np.sqrt(target[0].diagonal())
    p = 2 * m + 2
    t, w = np.polynomial.legendre.leggauss(16)
    t, w = np.repeat(t, 48), np.repeat(w, 48) / 96
    angle = np.tile(np.arange(48) * (np.pi / 24), 16)
    normal = np.column_stack((np.cos(angle), np.sin(angle), 0 * t))
    shapes = np.empty((len(t), p))
    shapes[:, 0], shapes[:, -1] = 1, -t
    for n in range(1, m + 1):
        shapes[:, 2 * n - 1] = np.cos(n * angle)
        shapes[:, 2 * n] = np.sin(n * angle)
    shapes *= w[:, None]
    error = np.zeros(2)
    for i, r in enumerate((a, b)):
        for j, s in enumerate((a, b)):
            x, y = r * normal, s * normal
            x[:, 2] = lengths[0] * (t - 1) / 2
            y[:, 2] = lengths[1] + lengths[2] * (t + 1) / 2
            delta = x[:, None] - y
            speed = i * normal[:, None] - j * normal
            d = np.linalg.norm(delta, axis=2)
            g = lengths[0] * lengths[2] / (4 * np.pi * d)
            slope = -g * np.sum(delta * speed, axis=2) / d**2
            block = shapes.T @ np.stack((g, b * slope)) @ shapes
            row = slice(3 * i * p, (3 * i + 1) * p)
            col = slice((3 * j + 2) * p, (3 * j + 3) * p)
            exact = target[:, row, col] * np.array([1, b])[:, None, None]
            diff = np.abs(block - exact) / np.outer(scale[row], scale[col])
            error = np.maximum(error, diff.max(axis=(1, 2)))
    return error


def _solver(a, b, lengths, m, order):
    from antsolve.solvers.joint import _shell
    from antsolve.solvers.joint.round import Path

    path = Path([0, 0, 0], [0, 0, 1])
    for width in lengths:
        path.line(width, 1)
    tube = path.tube(a, m=m)
    return np.stack([_shell.gram(tube, b, order=order, derivative=d) for d in (False, True)])


def compare(ratio, orders):
    a, m = 1e-3, 9
    lengths = a * np.array([0.4, 1e-4, 3.0, 1600.0])
    b = ratio * a
    target = _reference(a, b, lengths, m, 32)
    np.linalg.cholesky(target[0])
    scale = np.sqrt(target[0].diagonal())
    weight = np.array([1, b])[:, None, None] / np.outer(scale, scale)

    def difference(other):
        return np.max(np.abs(target - other) * weight, axis=(1, 2))

    yield "order64", difference(_reference(a, b, lengths, m, 64))
    yield "split", difference(_subdivide(a, b, lengths, m))
    p = 2 * m + 2
    error = np.zeros(2)
    for i, j in [(0, 0), (0, 1), (1, 1)]:
        for k, width in enumerate(lengths):
            rows = k * p + np.r_[0:p:2, p - 1]
            x, y = i * len(lengths) * p + rows, j * len(lengths) * p + rows
            direct = _axial(width, b if i else a, b if j else a, i, j, m)
            diff = np.abs(target[:, x, y] - direct) * weight[:, x, y]
            error = np.maximum(error, diff.max(axis=1))
    yield "axial", error
    yield "cartesian", _cartesian(a, b, m)
    for order in orders:
        yield f"solver{order}", difference(_solver(a, b, lengths, m, order))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compare", type=int, nargs="+", default=[], metavar="SOLVER_ORDER")
    args = parser.parse_args()
    print("b/a     check     max G      max b dG/db")
    for ratio in (1.05, 1.5):
        for check, error in compare(ratio, args.compare):
            print(f"{ratio:.2f}    {check:9s} {error[0]:.3e}  {error[1]:.3e}")
            if not check.startswith("solver") and not np.all(error < 1e-12):
                raise ArithmeticError(f"reference check failed for b/a={ratio}, {check}")


if __name__ == "__main__":
    main()
