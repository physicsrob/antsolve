"""Exploratory open-end controls on the straight dipole. See rims.md."""

import csv
from functools import lru_cache
from math import pi
from pathlib import Path

import torch

from antsolve.kernels import NEC2, Plan

from . import cylinder, meshes, observe, sinusoidal

K = NEC2.two_pi


def zero_tips(g, trial):
    """Cancel the end values while leaving the adjoining value and slope fixed."""
    out = trial.clone()
    for i, sign in ((0, -1), (-1, 1)):
        h = K * g.length[i] / 2
        cm = 2 * torch.sin(h / 2).square()
        sn = sign * torch.sin(h)
        value = trial[i, 0] + sn * trial[i, 1] - cm * trial[i, 2]
        # q(t) in the local basis 1, sin(kt), cos(kt) - 1 with t = 0 at center.
        q = torch.stack((cm, sn, -torch.cos(h))) / (2 * sn.square())
        out[i] -= q[:, None] * value
    return out


def conforming(g, trial):
    """Restore C1 joins at fixed center values before using the weak tube form."""
    n = len(g.length)
    center = trial[:, 0]
    h = K * g.length / 2
    # Unknowns b,c are endpoint contributions scaled so the segment's two
    # values are center +/- b + c. Its slopes divided by k are u b +/- v c.
    eye = torch.eye(n, dtype=h.dtype, device=h.device)
    left, right = torch.cat((-eye, eye), 1), torch.cat((eye, eye), 1)
    u, v = torch.diag(1 / torch.tan(h)), torch.diag(1 / torch.tan(h / 2))
    dl, dr = torch.cat((u, -v), 1), torch.cat((u, v), 1)
    matrix = torch.cat((left[:1], right[:-1] - left[1:], dr[:-1] - dl[1:], right[-1:]))
    rhs = torch.cat(
        (-center[:1], center[1:] - center[:-1], torch.zeros_like(center[1:]), -center[-1:])
    )
    b, c = torch.linalg.solve(matrix.to(center.dtype), rhs).chunk(2)
    return torch.stack(
        (center, b / torch.sin(h)[:, None], -c / (2 * torch.sin(0.5 * h).square()[:, None])), 1
    )


def audit(g, trial):
    """Check all trial columns, including those away from the terminals."""
    h = K * g.length[:, None] / 2
    a, b, c = trial.unbind(1)
    mid = a - 2 * c * torch.sin(h / 2).square()
    left, right = mid - b * torch.sin(h), mid + b * torch.sin(h)
    dl = K * (b * torch.cos(h) + c * torch.sin(h))
    dr = K * (b * torch.cos(h) - c * torch.sin(h))
    singular = torch.linalg.svdvals(a)
    tol = singular[0] * len(a) * torch.finfo(h.dtype).eps
    return dict(
        center_rank=int((singular > tol).sum()),
        center_condition=(singular[0] / singular[-1]).item(),
        trial_tip=torch.stack((left[0], right[-1])).abs().max().item(),
        join_jump=(left[1:] - right[:-1]).abs().max().item(),
        slope_jump=(dl[1:] - dr[:-1]).abs().max().item(),
    )


def _moments(phase, half):
    # sinc(half) - 1 loses digits on the short graded end panels. The cos-1
    # coefficients grow as the inverse square of length, magnifying this loss.
    x = half.square()
    small = x * (-1 / 6 + x * (1 / 120 + x * (-1 / 5040 + x * (1 / 362880 - x / 39916800))))
    m = torch.where(half < 0.1, small, torch.sinc(half / pi) - 1)
    return (1 + m) * torch.sin(phase), m - 2 * torch.sin(phase / 2).square() * (1 + m)


def overlap(p, q, length):
    """Nine exact overlap averages of f_i f_j - f'_i f'_j / k², row major."""
    p, q = K * p, K * q
    h = K * length / 2
    sp, cp = _moments(p, h)
    sq, cq = _moments(q, h)
    s, c = _moments(p + q, 2 * h)
    entries = (torch.ones_like(p), sq, cq, sp, -(c + 1), s - sp, cp, s - sq, c - cp - cq)
    return torch.stack(entries, -1)


def _pairs(x, y, axial, touching, radius, kernel, order):
    """At fixed separation the overlap length rises, stays flat, then falls."""
    short, long = torch.minimum(x, y), torch.maximum(x, y)
    widths = torch.stack((short, long - short, short), 1)
    pair, piece = torch.where(widths > 0)
    width = widths[pair, piece]
    center = axial[pair] + (piece - 1) * long[pair] / 2
    # i < j, both directed along +z. Avoid a fictitious gap at their join.
    center = torch.where(touching[pair] & (piece == 2), -width / 2, center)
    row, z, t, w = cylinder._panels(center, width, torch.zeros_like(width), radius, kernel, order)
    a, b = pair[row], piece[row, None]
    green = cylinder._green(
        z.flatten(), torch.zeros_like(z).flatten(), radius, kernel, order
    ).reshape_as(z)

    length = short[a, None] * torch.where(b == 0, t, torch.where(b == 2, 1 - t, 1.0))
    u, v = x[a, None], y[a, None]
    r = (t - 0.5) * width[row, None]
    p = torch.where(b == 1, torch.where(u > v, r, 0.0), (b - 1) * (u - length) / 2)
    q = torch.where(b == 1, torch.where(v > u, -r, 0.0), (1 - b) * (v - length) / 2)
    values = overlap(p, q, length) * (length * w * green)[..., None]
    integral = values.new_zeros((len(x), 9)).index_add(0, a, values.sum(1))
    return (1j * NEC2.eta * K / (4 * pi)) * integral.reshape(-1, 3, 3)


def weak(plan, g, trial, kernel, order):
    """The straight, ordered +z dipole only. Requires continuous zero-tip trials."""
    n = plan.n
    i, j = torch.triu_indices(n, n)
    args = (g.length[i], g.length[j], g.center[i, 2] - g.center[j, 2], j == i + 1)
    chunks = zip(*(x.split(1024) for x in args))
    values = torch.cat([_pairs(*part, g.radius[0], kernel, order) for part in chunks])
    block = values.new_empty((n, n, 3, 3))
    block[i, j] = values
    block[j, i] = values.mT
    t = trial.reshape(3 * n, n)
    matrix = t.mH @ block.permute(0, 2, 1, 3).reshape(3 * n, 3 * n) @ t
    mean = trial[:, 0] + trial[:, 2] * (torch.sinc(K * g.length[:, None] / (2 * pi)) - 1)
    return matrix, mean.mH @ plan.voltage


def solve_dipole(plan, g, *, order=16):
    """Expose the matched cylinder control to the cost and length-derivative studies."""
    if (
        plan.ground != -1
        or plan.m.loads
        or plan.ek
        or plan.profile != NEC2
        or g.length.ndim != 1
        or not (g.radius == g.radius[0]).all()
        or not (g.direction[:, 2] == 1).all()
        or not (g.center[:, :2] == 0).all()
        or not torch.allclose(
            g.center[1:, 2] - g.center[:-1, 2],
            (g.length[:-1] + g.length[1:]) / 2,
            rtol=1e-11,
            atol=1e-14,
        )
    ):
        raise ValueError("expected a single unloaded +z dipole ordered from end to end")
    trial = conforming(g, zero_tips(g, sinusoidal._trial(plan, g)))
    matrix, rhs = weak(plan, g, trial, "tube", order)
    coeff = torch.linalg.solve(matrix, rhs)
    center, b, c = (trial @ coeff).unbind(1)
    return sinusoidal.Solution(matrix, rhs, coeff, (center - c, b, c))


@lru_cache(maxsize=1)
def _references():
    path = Path(__file__).with_name("evidence") / "reference.csv"
    with path.open(encoding="utf-8") as stream:
        return {
            int(r["frequency_hz"]): r for r in csv.DictReader(stream) if r["study"] == "reference"
        }


def _record(sample, plan, g, method, order, check, matrix, rhs, coeff, currents, comparison=""):
    obs = observe.metrics(plan, g, **currents)
    ref = _references()[sample.frequency_hz]
    dz = complex(obs["r_ohm"] - float(ref["r_ohm"]), obs["x_ohm"] - float(ref["x_ohm"]))
    row = dict(
        hz=sample.frequency_hz,
        count=sample.count,
        parts=sample.parts,
        move=sample.move,
        method=method,
        order=order,
        segments=plan.n,
        unknowns=len(coeff),
        min_length_radius=(g.length / g.radius).min().item(),
        **check,
        condition=torch.linalg.cond(matrix).item(),
        solve_rel=((matrix @ coeff - rhs).norm() / rhs.norm()).item(),
        weak_matrix_rel=comparison,
        r_ohm=obs["r_ohm"],
        x_ohm=obs["x_ohm"],
        dr_ohm=dz.real,
        dx_ohm=dz.imag,
        dz_ohm=abs(dz),
        accepted_w=obs["accepted_w"],
        radiated_w=obs["radiated_w"],
    )
    for angle in (90, 45):
        re, im = f"theta{angle}_real_v", f"theta{angle}_imag_v"
        row[re], row[im] = obs[re], obs[im]
        target = complex(float(ref[f"e{angle}_real_v"]), float(ref[f"e{angle}_imag_v"]))
        row[f"d{angle}_v"] = abs(complex(obs[re], obs[im]) - target)
    return row


@torch.no_grad()
def rows(sample, order=16):
    if sample.case not in {"dipole", "graded"}:
        raise ValueError("only the straight dipole is supported")
    plan = Plan(sample.model)
    g = plan.geometry()
    original = sinusoidal._trial(plan, g)
    zero = zero_tips(g, original)
    clean = conforming(g, zero)
    nec_check, zero_check, clean_check = (audit(g, t) for t in (original, zero, clean))
    strong, drive = sinusoidal._system(plan, g, clean, "galerkin", order, order // 2)
    for method, trial, check in (
        ("center", original, nec_check),
        ("zero_center", zero, zero_check),
        ("galerkin", original, nec_check),
        ("zero", zero, zero_check),
        ("conforming", clean, clean_check),
        ("zero_weak", clean, clean_check),
        ("zero_tube", clean, clean_check),
    ):
        comparison = ""
        if method == "conforming":
            matrix, rhs = strong, drive
        elif method in ("zero_weak", "zero_tube"):
            kernel = "tube" if method == "zero_tube" else "reduced"
            matrix, rhs = weak(plan, g, trial, kernel, order)
            if method == "zero_weak":
                comparison = ((matrix - strong).norm() / strong.norm()).item()
        else:
            testing = "center" if method.endswith("center") else "galerkin"
            matrix, rhs = sinusoidal._system(plan, g, trial, testing, order, order // 2)
        coeff = torch.linalg.solve(matrix, rhs)
        a, b, c = (trial @ coeff).unbind(1)
        currents = dict(abc=(a - c, b, c), tube=method == "zero_tube")
        yield _record(
            sample, plan, g, method, order, check, matrix, rhs, coeff, currents, comparison
        )

    for method, kernel in (("linear", "reduced"), ("tube", "tube")):
        y = cylinder.solve(plan, g, kernel=kernel, order=order)
        currents = dict(endpoints=y.endpoints, tube=method == "tube")
        blank = dict.fromkeys(clean_check, "")
        yield _record(sample, plan, g, method, order, blank, y.matrix, y.rhs, y.coeff, currents)


def samples():
    for hz in (meshes.F0, 550_000_000):
        for count in (10, 24, 37, 64):
            yield meshes.dipole(count, hz=hz)
        for move in ("drive", "tip"):
            yield meshes.dipole(24, hz=hz, move=move)
    for s in meshes.graded():
        if s.case == "graded" and s.move == "tips" and (s.count, s.parts) in {(24, 3), (64, 6)}:
            yield s


def study():
    for sample in samples():
        yield from rows(sample)
        if sample.frequency_hz in (meshes.F0, 550_000_000) and (
            (sample.count, sample.move) == (24, "uniform") or sample.move == "tips"
        ):
            yield from rows(sample, order=24)


if __name__ == "__main__":
    from .run import write

    torch.set_num_threads(1)
    write(study())
