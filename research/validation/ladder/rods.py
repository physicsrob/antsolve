"""Morita and Faflick's coupled rods. A 2 V image drive gives 1 V above the plane."""

from math import pi

HEIGHT = {"open250": 0.250, "open500": 0.500, "folded250": 0.250}
SPACING = 0.040
RADIUS = 0.003175
UP = (0, 0, 1)
VOLTAGE = 2.0


def cuts(case):
    """Five specified electrical heights per pair and their physical positions in metres."""
    h = HEIGHT[case]
    return [(i * h, i * h / (2 * pi)) for i in range(1, 6)]


def geometry(case, *, level=1, m=1, span=0.020, bend=2.0):
    """Return the driven port and passive bodies in the full image, all perfectly conducting."""
    from antsolve.solvers.joint import TubePath

    height = HEIGHT[case]
    x = SPACING / 2
    turn = bend * RADIUS if case.startswith("folded") else 0.0
    side = height - turn - span / 2
    panels = round(height / 0.25) * 12 * level
    driven = TubePath((-x, 0, -height + turn), UP)
    driven.line(side, panels).line(span, 2 * level, drive=True).line(side, panels)
    if not turn:
        other = TubePath((x, 0, -height), UP)
        other.line(side, panels).line(span, 2 * level).line(side, panels)
        return driven.port(RADIUS, m=m), (other.tube(RADIUS, m=m),)
    for sign in (1, -1):
        driven.arc(turn, (sign, 0, 0), 3 * level)
        driven.line(SPACING - 2 * turn, 4 * level)
        driven.arc(turn, (0, 0, -sign), 3 * level)
        if sign == 1:
            driven.line(side, panels).line(span, 2 * level).line(side, panels)
    return driven.port(RADIUS, m=m, closed=True), ()


def surface(case, **kwargs):
    """Upper half is the physical test. Drive −x rod upwards and leave +x shorted."""
    from antsolve import DefaultSolver

    port, passive = geometry(case, **kwargs)
    return DefaultSolver().solve_surfaces(
        port,
        frequency_hz=300e6,
        passive_metals=passive,
        voltage=VOLTAGE,
        order=10,
        mutual_order=8,
    )


def currents(case, tx):
    from antsolve.solvers.joint.feeder import pair_currents

    planes = [z for _, z in cuts(case)]
    other = (0, 6) if case.startswith("folded") else (1, 0)
    return pair_currents(tx, (0, 0), other, planes, direction=UP)
