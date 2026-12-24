"""Independent ground integrals and image checks used by the wire tests."""

import numpy as np
import torch

from antsolve import Galerkin, parse_program
from antsolve.kernels import NEC2, ground_wave
from antsolve.solvers.deck import _conditions, _wires
from antsolve.solvers.integrals import assembly
from antsolve.solvers.problem import Sampling
from antsolve.system import program_grids

# Position, reflected position in the original order, cuts and driven interval.
HORIZONTAL = ("-.25 0 .17 .25 0 .17", "-.25 0 -.17 .25 0 -.17", 21, 11)
MONOPOLE = ("0 0 0 0 0 .25", "0 0 0 0 0 -.25", 11, 1)
REVERSED = ("0 0 .25 0 0 0", "0 0 -.25 0 0 0", 11, 11)
TILTED = ("0 0 0 .15 .05 .2", "0 0 0 .15 .05 -.2", 11, 1)
OBSERVE = """NE 0 3 1 1 .135 .11 0 .02 0 0
NH 0 3 1 1 .135 .11 0 .02 0 0
NE 0 4 1 1 .11 .035 .123 .02 0 0
NH 0 4 1 1 .11 .035 .123 .02 0 0
RP 0 5 4 0 0 0 20 60
EN
"""


def _decks(case):
    pos, image, n, feed = case
    base = f"CE\nGW 1 {n} {pos} .001\n"
    drive = f"FR 0 1 0 0 299.792458\nEX 0 1 {feed} 0 1 .7\n"
    pec = base + "GE 1\nGN 1\n" + drive + OBSERVE
    pair = base + f"GW 2 {n} {image} .001\nGE 0\n" + drive + f"EX 0 2 {feed} 0 -1 -.7\n" + OBSERVE
    return pec, pair


def _prepare(data, parts=1, *, table=None, dialect="free"):
    program = parse_program(data, dialect=dialect)
    event = program.executions[0]
    m = event.model
    sampling = Sampling.from_counts(tuple(w.n for w in m.wires), parts)
    system = Galerkin().prepare(
        _wires(m),
        sampling,
        torch.tensor(m.f * 1e6, dtype=torch.float64),
        conditions=_conditions(
            event, sampling, grids=program_grids(program, table), dialect=dialect
        ),
    )
    drives = tuple(
        sampling.voltage_on_segment(number, complex(v))
        for (_, number), (_, _, v) in zip(event.feeds, m.sources, strict=True)
    )
    return system, system.excite(drives)


def wire_matrix(plan, g, trial, order=12):
    """Isolate the installed wire operator from loads, drives and patches."""
    tested, mean = assembly.wire_map(plan, g, trial, order)
    return tested @ trial.flatten(0, 1), mean


K, ETA = NEC2.two_pi, NEC2.eta
OBLIQUE = """CE
GW 1 5 -.16 .06 .14 .16 -.04 .33 .001
GW 2 3 .02 .18 .11 -.05 .13 .29 .001
GE 1
GN 0 0 0 0 13 .005
FR 0 1 0 0 287.3
EX 0 1 3 0 1
XQ
EN
"""
ANGLES = np.deg2rad([[0, 17, 44, 72, 85], [23, 80, 218, 99, 12]])
SITES = np.array(
    [[0.32, -0.18, 0.08], [0.42, 0.25, 0.12], [-0.1, -0.15, 0.51], [0.60, -0.84, 1.25]]
)


def _dot(a, b):
    return (a * b).sum(-1)


def _ray(direction, delta, radius=0):
    """Direct E dyad and curl H at the actual integration points, in wavelengths."""
    square = _dot(delta, delta) + radius**2
    r = np.sqrt(square)
    q = K * r
    phase = np.exp(-1j * q) / r**3
    parallel = (q**2 - 1 - 1j * q)[..., None] * direction
    radial = ((3 + 3j * q - q**2) * _dot(delta, direction) / square)[..., None] * delta
    e = (-1j * ETA / (4 * np.pi * K)) * phase[..., None] * (parallel + radial)
    h = (phase * (1 + 1j * q) / (4 * np.pi))[..., None] * np.cross(direction, delta)
    return e, h


class _Quadrature:
    """Integrate each image segment and each receiver separately in NumPy."""

    def __init__(self, g, soil, trial, order):
        self.wave = g.wavelength.item()
        self.eps = soil[0] - 1j * NEC2.soil_loss * self.wave * soil[1]
        self.centers, self.axes = g.center.numpy(), g.direction.numpy()
        self.radius = g.radius.numpy()
        x, w = np.polynomial.legendre.leggauss(order)
        half = g.length.numpy()[:, None] / 2
        phase = K * half * x
        basis = np.stack([np.ones_like(phase), np.sin(phase), np.cos(phase) - 1], axis=-1)
        values = basis @ trial.numpy()
        self.mean = (w @ values) / 2
        self.weighted = (values * (w * half)[..., None]).reshape(-1, len(half))
        self.xyz = self.centers[:, None] + self.axes[:, None] * (half * x)[..., None]
        self.flip = np.array([1.0, 1.0, -1.0])

    def factors(self, cosine, displacement=None):
        # TM/TE in the convention where both tend to +1 for a perfect mirror.
        root = np.sqrt(self.eps - 1 + cosine**2)
        return (self.eps * cosine - root) / (self.eps * cosine + root), (root - cosine) / (
            root + cosine
        )

    def reflect(self, data, displacement, radius=0, magnetic=False):
        # These oblique wires avoid the vertical-ray degeneracy.
        transverse = np.cross([0, 0, 1], displacement)
        transverse /= np.linalg.norm(transverse, axis=-1, keepdims=True)
        distance = np.sqrt(_dot(displacement, displacement) + radius**2)
        tm, te = self.factors(displacement[..., 2] / distance, displacement)
        if magnetic:
            tm, te = te, tm
        planar = _dot(data, transverse)[..., None] * transverse
        return te[..., None] * planar + tm[..., None] * (data - planar)

    def image_matrix(self):
        points = self.xyz[:, :, None, None, :]
        source = self.xyz * self.flip
        # The matrix uses the testing wire radius in the scalar Green distance.
        a = self.radius[:, None, None, None]
        e, _ = _ray(self.axes[:, None] * self.flip, points - source, a)
        center_ray = points - self.centers[:, None] * self.flip
        projected = _dot(self.reflect(e, center_ray, a), self.axes[:, None, None, None, :])
        # The image contributes +E_image to the integral of minus total E.
        z = projected.reshape(len(self.weighted), -1)
        return self.weighted.conj().T @ z @ self.weighted

    def near(self, coeff, sites=SITES):
        observer = sites[:, None, :] / self.wave
        weighted = (self.weighted @ coeff).reshape(*self.xyz.shape[:2], 1)

        def contribution(mirror):
            delta = observer[:, :, None, :] - self.xyz * mirror
            e, h = _ray(self.axes[:, None] * mirror, delta)
            return (weighted * e).sum(-2), (weighted * h).sum(-2)

        direct = contribution(1)
        image = contribution(self.flip)
        delta = observer - self.centers * self.flip
        return [
            (a - self.reflect(b, delta, magnetic=bool(k))).sum(1) / self.wave
            for k, (a, b) in enumerate(zip(direct, image, strict=True))
        ]

    def far(self, coeff):
        theta, phi = ANGLES
        st, ct, sp, cp = np.sin(theta), np.cos(theta), np.sin(phi), np.cos(phi)
        ray = np.stack([st * cp, st * sp, ct], axis=-1)
        test = np.stack(
            [np.stack([ct * cp, ct * sp, -st], axis=-1), np.stack([-sp, cp, 0 * sp], axis=-1)],
            axis=1,
        )
        weighted = (self.weighted @ coeff).reshape(self.xyz.shape[:2])

        def contribution(mirror):
            phase = _dot(ray[:, None, None, :], self.xyz * mirror)
            moment = (np.exp(1j * K * phase) * weighted).sum(-1) @ (self.axes * mirror)
            return -1j * ETA * K / (4 * np.pi) * _dot(test, moment[:, None, :])

        return contribution(1) - np.column_stack(self.factors(ct)) * contribution(self.flip)


SCREEN = "GN 0 32 0 0 13 .005 .103 .001"
SOMMERFELD = "GN 2 0 0 0 13 .005"


def horizontal(height, ground):
    return f"""CE
GW 1 7 -.25 0 {height} .25 0 {height} .001
GE 1
{ground}
FR 0 1 0 0 299.8
EX 0 1 4 0 1
XQ
EN
"""


def _cubic(grid, x, y, components=slice(2, 4)):
    """Direct Lagrange interpolation of the selected SOMNEC components."""

    def stencil(t, n):
        start = (3 * np.floor(t / 3)).astype(int).clip(0, n - 4)
        q = t - start
        weights = np.stack(
            [
                -(q - 1) * (q - 2) * (q - 3) / 6,
                q * (q - 2) * (q - 3) / 2,
                -q * (q - 1) * (q - 3) / 2,
                q * (q - 1) * (q - 2) / 6,
            ],
            axis=-1,
        )
        return start[..., None] + np.arange(4), weights

    i, a = stencil(x, grid.shape[0])
    j, b = stencil(y, grid.shape[1])
    data = grid[i[..., :, None], j[..., None, :], components]
    return np.einsum("...i,...j,...ijk->k...", a, b, data)


def _table_x(region, dx, radius, height):
    # The x-oriented source shifts the receiver to y = −a. The receiving
    # tangent picks out cos²(phi) ERH − sin²(phi) EPH.
    rho = np.hypot(dx, radius)
    r = np.hypot(rho, height)
    theta = np.arctan2(height, rho)
    assert (r > 0.2).all() and (theta > 0.3490658504).all()
    erh, eph = _cubic(region.numpy(), (r - 0.2) / 0.1, (theta - 0.3490658504) / 0.1745329252)
    return np.exp(-1j * K * r) / r * (dx**2 * erh - radius**2 * eph) / rho**2


def _norton_x(eps, dx, radius, height):
    # Take the image alone from the *separate* cylindrical RP 1 routine.
    # GWAVE still contains the point image represented in the wire term.
    rho = np.hypot(dx, radius)
    r = torch.from_numpy(np.hypot(rho, height))
    rk = -1j * K * r
    sine = height / r
    image = torch.exp(rk) / r, sine, 1 - sine**2, rk, (1 - 1 / rk) / rk
    zero = torch.zeros_like(r)
    _, _, erh, _, eph = ground_wave._gwave((zero,) * 5, image, 1 / np.sqrt(eps))
    projected = (dx**2 * erh.numpy() - radius**2 * eph.numpy()) / rho**2
    # Restore exactly the historical SFLDS normalization for the point
    # dipole that must be removed from the GWAVE contribution.
    factor = 4.77134 / (NEC2.eta / (4 * np.pi * K))
    return projected + factor * (eps - 1) / (eps + 1) * _dipole_x(dx, radius, height)


def _dipole_x(dx, radius, height):
    ray = np.stack(np.broadcast_arrays(dx, -radius, height), -1)
    return _ray(np.array([1.0, 0.0, 0.0]), ray)[0][..., 0]


class _Horizontal(_Quadrature):
    """Use ordinary Gauss panels in Cartesian x, with analytic switch points."""

    def __init__(self, plan, g, trial, order):
        super().__init__(g, plan.soil, trial, order)
        self.height = 2 * self.centers[0, 2]
        self.screen = plan.screen
        self.table = plan.sommerfeld.table if plan.sommerfeld else None
        axis = self.centers[:, 0]
        if self.screen:
            # For equal heights the specular x is the midpoint.
            width = self.screen.radius * self.screen.count
            edge = 2 * np.sqrt(self.screen.length**2 - width**2)
            cuts = np.concatenate((edge - axis, -edge - axis))
        elif self.height**2 < 0.95:
            edge = np.sqrt(0.95 - self.height**2)
            cuts = np.concatenate((axis + edge, axis - edge))
        else:
            # Resolve the rapid polarization change across the image axis.
            cuts = np.concatenate((axis - 2 * self.radius, axis, axis + 2 * self.radius))
        x, w = np.polynomial.legendre.leggauss(order)
        half = g.length[0].item() / 2
        receivers, weights = [], []
        for center, local in zip(axis, trial.numpy(), strict=True):
            ends = np.unique(np.r_[-half, half, np.clip(cuts - center, -half, half)])
            widths = np.diff(ends) / 2
            s = (ends[:-1, None] + widths[:, None] * (x + 1)).flatten()
            basis = np.stack([np.ones_like(s), np.sin(K * s), np.cos(K * s) - 1], axis=-1)
            receivers.append(center + s)
            weights.append((basis @ local) * np.outer(widths, w).reshape(-1, 1))
        self.x = np.concatenate(receivers)[:, None]
        self.test = np.concatenate(weights)

    def screen_factor(self, dx, a):
        # Decompose the soil/screen admittance explicitly. Horizontal x
        # fields see only TM because every specular point is on the x axis.
        screen = self.screen
        width = screen.count * screen.radius
        rho = np.hypot(self.x - dx / 2, width)
        wire = 1j * NEC2.screen_scale / screen.count * rho * np.log(rho / width)
        soil = np.sqrt(self.eps)
        u = np.where(rho <= screen.length, wire / (NEC2.eta + soil * wire), 1 / soil)
        c = self.height / np.sqrt(dx**2 + self.height**2 + a**2)
        b = u * np.sqrt(1 - u**2 * (1 - c**2))
        return (c - b) / (c + b)

    def image_matrix(self):
        a, h = self.radius[0], self.height
        center = self.x - self.centers[:, 0]
        dx = self.x[..., None] - self.xyz[..., 0]
        image = _dipole_x(dx, a, h)
        if self.screen:
            z = self.screen_factor(center, a)[..., None] * image
        else:
            z = (self.eps - 1) / (self.eps + 1) * image
            near = center**2 + h**2 <= 0.95
            if near.any():
                z[near] -= _table_x(self.table.regions[2], dx[near], a, h)
            if (~near).any():
                # The Norton substitution weights the integrated source
                # moment, holding its center ray fixed across source nodes.
                z[~near] -= _norton_x(self.eps, center[~near], a, h)[:, None]
        return self.test.conj().T @ z.reshape(len(self.x), -1) @ self.weighted


def _elbow(ground, parts=1, table=None):
    h, kh = (0.14, 0.327) if ground == SCREEN else (0.47, 0.981)
    text = f"""CE
GW 1 7 -.34 0 {h} .01 0 {h} .003
GW 2 5 .01 0 {h} .18 .10 {h + 0.06} .0007
GE 1
{ground}
EK
KH 0 0 0 0 {kh}
LD 2 1 0 0 120 2e-8 0
LD 5 0 0 0 1e6
LD 3 2 2 4 220 3e-8 0
FR 0 1 0 0 299.8
EX 2 1 1 0 50 67 30 0 0 .55
XQ
EN
"""
    event = parse_program(text).executions[0]
    sampling = Sampling.from_counts((7, 5), parts)
    conditions = _conditions(event, sampling, {event.job: table}, "free")
    return _wires(event.model), sampling, conditions, event.incident
