"""A few exactly swept tubes, with a parallel-transport frame and fixed drives."""

from dataclasses import dataclass
from math import pi

import numpy as np

F0 = 299_792_458
WIDTH = 0.5 / 21
A = 0.001


@dataclass(frozen=True)
class Tube:
    hz: float
    a: float
    origin: np.ndarray
    tangent: np.ndarray
    e1: np.ndarray
    e2: np.ndarray
    curvature: np.ndarray
    length: np.ndarray
    drive: np.ndarray
    section: np.ndarray
    joint: np.ndarray
    # Each pair of integers in joint names start/end nodes. -1 means an open tip.

    @property
    def n(self):
        return len(self.length)

    @property
    def k(self):
        return 6.283185308 * self.hz / 299.8e6

    def frame(self, i, u):
        """Center, unit tangent, and transverse unit vectors at fraction u in panel i."""
        i, u = np.broadcast_arrays(i, u)
        c = self.curvature[i]
        x = self.length[i] * u
        angle = np.linalg.norm(c, axis=-1) * x
        # Entire functions avoid any need for a special straight-panel frame.
        b = (x * np.sinc(angle / pi))[..., None]
        d = (0.5 * (x * np.sinc(angle / (2 * pi))) ** 2)[..., None]
        v, w = c[..., 0, None], c[..., 1, None]
        t, e, f = self.tangent[i], self.e1[i], self.e2[i]
        normal = v * e + w * f
        change = b * t + d * normal
        return (
            self.origin[i] + change,
            np.cos(angle)[..., None] * t + b * normal,
            e - v * change,
            f - w * change,
        )


class _Path:
    def __init__(self, origin, direction, first):
        self.p = np.asarray(origin, float)
        self.t = np.asarray(direction, float)
        self.e = np.asarray(first, float)
        self.f = np.cross(self.t, self.e)
        self.steps = []

    def line(self, length, panels, *, grading=1, drive=False, move=False):
        cuts = np.linspace(0, 1, panels + 1)
        if grading > 0:
            cuts = cuts**grading
        else:
            cuts = 1 - (1 - cuts) ** (-grading)
        if move:
            if panels < 2:
                raise ValueError("moving a cut requires two panels")
            if grading > 0:
                cuts[1] *= 0.5
            else:
                cuts[-2] = 1 - (1 - cuts[-2]) * 0.5
        self._step(length, cuts, drive, np.zeros(2))
        self.p = self.p + length * self.t

    def arc(self, radius, outgoing, panels):
        normal = np.asarray(outgoing, float)
        c = np.array([normal @ self.e, normal @ self.f]) / radius
        self._step(pi * radius / 2, np.linspace(0, 1, panels + 1), False, c)
        v = self.t + normal
        self.p = self.p + radius * v
        self.e = self.e - v * (self.e @ normal)
        self.f = self.f - v * (self.f @ normal)
        self.t = normal

    def _step(self, length, cuts, drive, c):
        if length <= 0:
            raise ValueError("reversed or empty section")
        self.steps.append(
            (self.p, self.t, self.e, self.f, c, length, 1 / length if drive else 0.0, cuts)
        )

    def tube(self, hz, a=A, closed=False):
        p, t, e, f, c, lengths, v, cuts = zip(*self.steps, strict=True)
        steps = Tube(hz, a, *map(np.array, (p, t, e, f, c, lengths, v)), None, None)
        section = np.repeat(np.arange(len(cuts)), [len(x) - 1 for x in cuts])
        frame = steps.frame(section, np.concatenate([x[:-1] for x in cuts]))
        length = np.concatenate([np.diff(x) * s for x, s in zip(cuts, lengths, strict=True)])
        node = np.arange(len(section) + 1)
        node[-1] = 0 if closed else -1
        if not closed:
            node[0] = -1
        joint = np.stack((node[:-1], node[1:]), axis=1)
        if np.max(np.linalg.norm(steps.curvature, axis=-1)) * a >= 1:
            raise ValueError("centerline radius must exceed wire radius")
        return Tube(
            hz, a, *frame, steps.curvature[section], length, steps.drive[section], section, joint
        )


def ring(radius=0.010, panels=8, *, hz=F0):
    if panels < 4:
        raise ValueError("use four or more ring panels")
    p = _Path((radius, 0, 0), (0, 1, 0), (-1, 0, 0))
    p._step(2 * pi * radius, np.linspace(0, 1, panels + 1), True, np.array([1 / radius, 0.0]))
    return p.tube(hz, closed=True)


def straight(n=24, parts=3, *, hz=F0, pair=False, grading=2):
    """Open dipole or parallel pair, both oriented toward increasing coordinate."""

    def single(index):
        p = (
            _Path((-0.25, 0, 0.010 * index), (1, 0, 0), (0, 0, 1))
            if pair
            else _Path((0, 0, -0.25), (0, 0, 1), (1, 0, 0))
        )
        arm = (0.5 - WIDTH) / 2
        p.line(arm, n, grading=grading)
        p.line(WIDTH, parts, drive=not index)
        p.line(arm, n, grading=-grading)
        return p.tube(hz)

    first = single(0)
    if not pair:
        return first
    second = single(1)
    second.section[:] += 3
    second.joint[second.joint >= 0] += first.n
    return Tube(
        hz,
        A,
        *(
            np.concatenate((getattr(first, name), getattr(second, name)))
            for name in (
                "origin",
                "tangent",
                "e1",
                "e2",
                "curvature",
                "length",
                "drive",
                "section",
                "joint",
            )
        ),
    )


def bend(level=1, radius=0.010, *, reach=0.25, move=False, hz=F0, arcs=None):
    """The drive stays on straight metal from z=-50 to -25 mm at all radii."""
    q = level
    p = _Path((0, 0, -reach), (0, 0, 1), (1, 0, 0))
    p.line(reach - 0.10, 6 * q, grading=3)
    p.line(0.04, 2 * q)
    p.line(0.01, q)
    p.line(0.025, 4 * q, drive=True)
    p.line(0.003, q)
    p.line(0.022 - radius, 2 * q, grading=-2, move=move)
    p.arc(radius, (1, 0, 0), 3 * q if arcs is None else arcs)
    p.line(0.022 - radius, 2 * q, grading=2, move=move)
    p.line(0.038, 2 * q)
    p.line(0.04, 2 * q)
    p.line(reach - 0.10, 6 * q, grading=-3)
    return p.tube(hz)


def doublet(
    level=1,
    radius=0.010,
    *,
    reach=10.0,
    spacing=0.050,
    move=False,
    hz=7_100_000,
    arcs=None,
    exchange=0.0,
):
    """The upper radius varies while bottom radius stays 5 mm at both terminals."""
    q = level
    bot = 0.005
    count = 3 * q if arcs is None else arcs
    left, right = reach - exchange, reach + exchange
    p = _Path((-left, -spacing / 2, 15), (1, 0, 0), (0, 0, 1))

    def far():
        p.line(0.2, q)
        p.line(0.2, q)

    def side(r, enter, shift):
        factor = -3 if enter else 3
        if enter:
            far()
        p.line(0.3 - r, 5 * q, grading=factor, move=shift)
        if not enter:
            far()

    p.line(left - 0.7, 10 * q, grading=3)
    side(radius, True, move)
    p.arc(radius, (0, 0, -1), count)
    side(radius, False, move)
    p.line(12.6, 10 * q)
    side(bot, True, False)
    p.arc(bot, (0, 1, 0), count)
    p.line(spacing - 2 * bot, 4 * q, drive=True)
    p.arc(bot, (0, 0, 1), count)
    side(bot, False, False)
    p.line(12.6, 10 * q)
    side(radius, True, move)
    p.arc(radius, (1, 0, 0), count)
    side(radius, False, move)
    p.line(right - 0.7, 10 * q, grading=-3)
    return p.tube(hz)
