"""A shielded feed below a monopole on a box or a conducting sheet. Air throughout. All lengths in m."""

from dataclasses import dataclass
from math import ceil, exp, log2, pi, sqrt
import numpy as np
from scipy import linalg
from antsolve.solvers.joint import bond, mesh, metal
from antsolve.solvers.joint.types import Port, ETA, K_PER_HZ

from ..square import sector, observe
from .profile import impedance

A = 0.0008
HEIGHT = 0.06
DEPTH = 0.016
Z0 = 50.0
B = A * exp(2 * pi * Z0 / ETA)


@dataclass(frozen=True)
class Fixture:
    position: str = "center"
    around: int = 16
    line: int = 20
    axial: int = 24
    rings: int = 12
    sides: int = 4
    margins: int = 8
    cap: bool = True
    depth: float = DEPTH
    screen: float = 0.780
    radius: float = A
    pin: float = A
    wall: float = B
    pin_height: float = 0.0
    length: float = HEIGHT

    @property
    def scale(self):
        return self.radius / A

    @property
    def center(self):
        return (0.0515 / sqrt(2),) * 2 if self.position == "corner" else (0.0, 0.0)

    @property
    def roof(self):
        return 0.1 if self.position in ("center", "corner") else 0.0


def _wedges(cfg, outer, z=None, inner=None, *, original_wall=None, refinement=1):
    # From the rod tip, go down through the roof to the cable short.
    # Turn outwards across the short and return along the inner shield.
    radii = np.geomspace(cfg.pin, cfg.wall, 1 + refinement * (inner or cfg.around // 4))
    line = np.linspace(-cfg.depth * cfg.scale, 0.0, cfg.line + 1)
    if z is None:
        z = np.linspace(0.0, cfg.length - cfg.pin_height, cfg.axial + 1)
        for j in range(1, cfg.axial // 4):
            z[j] *= (4 * j / cfg.axial) ** 0.5
            z[-j - 1] = cfg.length - cfg.pin_height - z[j]

    theta = np.linspace(0.0, pi / 4, cfg.around // 8 + 1)
    e = np.stack((np.cos(theta), np.sin(theta), np.zeros_like(theta)), axis=1)
    e[-1, 1] = e[-1, 0]

    def wall(r, t):
        return r * e[:, None] + (cfg.roof + t)[None, :, None] * [0, 0, 1]

    transition = []
    if cfg.pin_height:
        # Pin under a flat transition to the full rod radius.
        intervals = refinement * ceil(cfg.pin_height / cfg.pin)
        pin = np.r_[line[:-1], np.linspace(0.0, cfg.pin_height, intervals + 1)]
        cells = refinement * ceil(3 * log2(cfg.radius / cfg.pin))
        shoulder = np.geomspace(cfg.radius, cfg.pin, cells + 1)[:, None, None] * e
        shoulder[:, :, 2] = cfg.roof + cfg.pin_height
        transition = [bond._split(wall(cfg.pin, pin)), bond._split(shoulder)]
        rod = wall(cfg.radius, z + cfg.pin_height)
    else:
        rod = wall(cfg.radius, np.r_[line[:-1], z])
    cap = []
    if cfg.cap:
        tip = (0.0, 0.0, rod[0, -1, 2])
        cap.append(np.array([[tip, a, b] for a, b in zip(rod[:, -1], rod[1:, -1])]))
    short = radii[:, None, None] * e
    short[:, :, 2] = cfg.roof + line[0]
    if original_wall is None:
        rings = np.geomspace(cfg.wall, outer, cfg.rings + 1)
    else:
        # Fill only the strip inside the previous aperture.
        rings = np.r_[
            np.geomspace(cfg.wall, original_wall, 16 * refinement + 1)[:-1],
            np.geomspace(original_wall, outer, cfg.rings + 1),
        ]
    arc = rings[:, None, None] * e
    arc[:, :, 2] = cfg.roof
    return np.concatenate(
        [
            bond._split(rod),
            *transition,
            bond._split(short),
            bond._split(wall(cfg.wall, line[::-1])),
            bond._split(arc),
            *cap,
        ]
    ), arc[-1]


def build(cfg):
    size = 0.1
    x, y = (bond._halves(size, coord, cfg.sides) for coord in cfg.center)
    outer = 0.7 * min(d[1] for _, d in x + y)
    arcs = _wedges(cfg, outer)
    margins = bond._margins(cfg.screen, cfg.margins, size, size) if cfg.roof else None
    body = bond._mesh(x, y, *arcs, cfg.roof, cfg.sides, cfg.center, False, margins)
    if not cfg.roof:
        p = body.points.copy()
        x = np.abs(p[:, :2]).max(axis=1)
        rim = x == 0.05
        angles = np.sort(np.arctan2(p[rim, 1], p[rim, 0]))
        radius = 0.05 * np.sqrt(2 * pi / np.sin(np.roll(angles, -1) - angles).sum())
        first = np.min(np.abs(p[rim & (p[:, 1] != 0), 1]))
        keep = (x >= first) & (p[:, 2] == 0)
        r = np.linalg.norm(p[keep, :2], axis=1)
        p[keep, :2] *= (radius * x[keep] / 0.05 / r)[:, None]
        body = mesh.surface(p, body.triangles)
    return body


def drives(cfg, body):
    xyz = body.xyz
    pin = np.linalg.norm(xyz[:, :, :2] - cfg.center, axis=-1).max(axis=1) <= cfg.pin * 1.000001
    s = (cfg.roof - xyz[:, :, 2]) / cfg.scale
    for lo in (0.0128, 0.0144):
        hi = 0.0152
        d = np.zeros((len(s), 3))
        d[pin & (s.min(axis=1) >= lo - 1e-12) & (s.max(axis=1) <= hi + 1e-12), 2] = 1 / (
            (hi - lo) * cfg.scale
        )
        yield Port(body, d)


def current(cfg, port, j, depths, copies):
    body = port.surface
    xyz = body.xyz
    pin = np.linalg.norm(xyz[:, :, :2] - cfg.center, axis=-1).max(axis=1) <= cfg.pin * 1.000001
    s = cfg.roof - xyz[:, :, 2]
    out = []
    for d in depths:
        rows = pin & ((abs(s - d) < 1e-12).sum(axis=1) == 2) & (s.max(axis=1) > d + 1e-12)
        labels = body.mapping[rows][s[rows] > d + 1e-12]
        if len(labels) * copies != cfg.around or (labels == 0).any():
            raise RuntimeError(f"missing current at plane {d}")
        out.append(np.sign(labels) @ j[abs(labels) - 1])
    return np.array(out) * copies


def power(group, s, j, k):
    """Independent full-sphere far field using the same mirrors as the solve."""
    pos, moments = observe._moments(s, j, 4)
    # Rotate rays to source coordinates. Divide azimuth by the mirror group.
    mu, w = np.polynomial.legendre.leggauss(36)
    count = 64 // len(group)
    start = 0.0 if len(group) == 8 else -3 * pi / 4
    phi = start + (np.arange(count) + 0.5) * 2 * pi / 64
    v = np.repeat(mu, count)
    theta = np.tile(phi, len(mu))
    xy = np.sqrt(1 - v * v)
    rays = np.column_stack((xy * np.cos(theta), xy * np.sin(theta), v))
    f = np.zeros((len(rays), 3, j.shape[1]), complex)
    batch = max(1, 262144 // len(pos))
    for g in group:
        for i in range(0, len(rays), batch):
            rows = slice(i, i + batch)
            phase = np.exp(1j * k * ((rays[rows] @ g.T) @ pos.T))
            f[rows] += g.T @ (phase @ moments).reshape(len(phase), 3, -1)
    f -= rays[:, :, None] * np.einsum("ti,tip->tp", rays, f)[:, None, :]
    intensity = (abs(f) ** 2).sum(axis=1)
    return ETA * (k / (4 * pi)) ** 2 * (np.repeat(w * 2 * pi / count, count) @ intensity)


def solve(cfg, mhz, order=8, body=None):
    if body is None:
        body = build(cfg)
    diag = cfg.position == "corner"
    group = sector.DIAGONAL if diag else sector.D4
    reduce = sector.diagonal if diag else sector.eighth
    ports = list(map(reduce, drives(cfg, body)))
    s = ports[0].surface
    rhs = np.column_stack([metal.drive(p) for p in ports])
    k = mhz * 1e6 * K_PER_HZ
    z = sector.matrix(s, k, order, diagonal=diag)
    j = linalg.solve(z, rhs, assume_a="sym")
    work = len(group) * rhs.T @ j
    res = np.linalg.norm(z @ j - rhs, axis=0) / np.linalg.norm(rhs, axis=0)
    depths = np.arange(3, 14) * 0.0008 * cfg.scale
    i = current(cfg, ports[0], j, depths, len(group))
    matrix = np.column_stack([np.cos(k * depths), 1j * np.sin(k * depths)])
    u, v = np.linalg.lstsq(matrix, i, rcond=None)[0]
    u2, v2 = np.linalg.lstsq(matrix[2:-2], i[2:-2], rcond=None)[0]
    fit = np.linalg.norm(matrix @ np.stack([u, v]) - i, axis=0) / np.linalg.norm(i, axis=0)
    z0 = impedance(cfg.around, cfg.wall / cfg.pin)
    accepted = work.diagonal().real
    y = 1e3 * u / (v * z0)
    y2 = 1e3 * u2 / (v2 * z0)
    radiated = power(group, s, j, k)
    return dict(
        unknowns=s.n,
        z0=z0,
        G_mS=y[0].real,
        B_mS=y[0].imag,
        narrow_G_mS=y[1].real,
        narrow_B_mS=y[1].imag,
        window_mS=np.max(abs(y - y2)),
        fit=fit.max(),
        residual=res.max(),
        min_G_mS=np.linalg.eigvalsh((work + work.conj().T) / 2).min() * 1000,
        exchange_S=abs(work[1, 0] - work[0, 1]),
        accepted_mW=accepted[0] * 500,
        line=np.max(abs(np.real(u.conj() * v * z0) / accepted - 1)),
        balance=np.max(abs(radiated / accepted - 1)),
    )
