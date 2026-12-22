"""Open circular metal with one quarter turn."""

from antsolve.solvers.joint.round import Path

WIRE_RADIUS = 0.001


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
