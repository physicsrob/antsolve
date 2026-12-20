"""Open circular metal at the physical dimensions of the bend and doublet studies."""

from numbers import Integral

from necneo.solvers.joint.round import Path

WIRE_RADIUS = 0.001
SUPPORT_RADIUS = 0.010


def bend(level=1, radius=0.010, *, m=2, reach=0.25, move=False, arcs=None):
    """Quarter turn. The impressed field covers z = −50 to −25 mm, directed up."""
    q = level
    p = Path((0, 0, -reach), (0, 0, 1), (1, 0, 0))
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
    return p.port(WIRE_RADIUS, m=m)


def doublet(
    level=1, radius=0.010, *, m=2, reach=10.0, spacing=0.050, move=False, arcs=None, exchange=0.0
):
    """One metal path, from the −x tip down the −y leg and up the +y leg.

    The upper two turns have the given centerline radius. Both lower
    turns retain a 5 mm radius. Positive exchange transfers length from
    the left arm to the right. All distances are metres.
    """
    q = level
    bottom = 0.005
    count = 3 * q if arcs is None else arcs
    left, right = reach - exchange, reach + exchange
    p = Path((-left, -spacing / 2, 15), (1, 0, 0), (0, 0, 1))

    # The cuts and section boundaries match experiments.bends.geometry.
    # Refine straight metal toward every turn without moving the endpoints.
    def approach(r, shift=False):
        p.line(0.2, q)
        p.line(0.2, q)
        p.line(0.3 - r, 5 * q, grading=-3, move=shift)

    def depart(r, shift=False):
        p.line(0.3 - r, 5 * q, grading=3, move=shift)
        p.line(0.2, q)
        p.line(0.2, q)

    p.line(left - 0.7, 10 * q, grading=3)
    approach(radius, move)
    p.arc(radius, (0, 0, -1), count)
    depart(radius, move)
    p.line(12.6, 10 * q)
    approach(bottom)
    p.arc(bottom, (0, 1, 0), count)
    p.line(spacing - 2 * bottom, 4 * q, drive=True)
    p.arc(bottom, (0, 0, 1), count)
    depart(bottom)
    p.line(12.6, 10 * q)
    approach(radius, move)
    p.arc(radius, (1, 0, 0), count)
    depart(radius, move)
    p.line(right - 0.7, 10 * q, grading=-3)
    return p.port(WIRE_RADIUS, m=m)


def support(gap=0.050, *, m=2, panels=40, spacing=0.050):
    """Passive tube from z = 2 to 14 m beyond the positive-y leg.

    Gap is the surface-to-surface air clearance. For a differentiable
    sweep keep this mesh fixed and translate it along positive y.
    """
    if not isinstance(panels, Integral) or panels < 2 or panels % 2:
        raise ValueError("support panels must be a positive even count")
    if gap <= 0 or spacing <= 0:
        raise ValueError("support clearance and leg spacing must be positive")
    y = spacing / 2 + WIRE_RADIUS + SUPPORT_RADIUS + gap
    p = Path((0, y, 2), (0, 0, 1), (1, 0, 0))
    p.line(6.0, panels // 2, grading=2)
    p.line(6.0, panels // 2, grading=-2)
    return p.tube(SUPPORT_RADIUS, m=m)
