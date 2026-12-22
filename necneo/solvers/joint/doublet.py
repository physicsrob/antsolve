"""One continuous round wire from tip to tip through a two-wire feeder."""

from dataclasses import dataclass
from math import hypot
from numbers import Integral

import numpy as np

from . import mesh, round
from .types import Port


@dataclass(frozen=True, eq=False)
class LadderFedDoublet(Port):
    """A surface port with two parallel, separately measurable feeder legs."""

    def legs(self, *, body=0):
        """Select the plus leg, then minus leg, for pair_currents or pair_current_rms.

        Use the metal's zero-based body index if it is not first in the
        assembly. With direction along the line from feed to arms, positive
        differential current flows toward the plus tip.
        """
        if isinstance(body, bool) or not isinstance(body, Integral) or body < 0:
            raise ValueError("body must be a nonnegative integer")
        # The first and third turns enter the down and up legs. Section
        # labels survive changes to the end grading and jacket alignment.
        tube = self.surface
        top_minus, _, feed_plus, _ = np.unique(tube.section[tube.curvature.any(axis=1)])
        return (body, int(feed_plus) + 1), (body, int(top_minus) + 1)


def _arm(vector, up, radius):
    """Return the outward arm direction and the tangent setback at its bend."""
    arm = round._unit(vector, "arm vector")
    # A circle between rays -up and arm shortens each ray by r tan(turn/2).
    # The ratio of chord lengths avoids acos near a flat or folded bend.
    chord, diagonal = hypot(*(up - arm)), hypot(*(up + arm))
    if min(chord, diagonal) < 64 * np.finfo(float).eps:
        raise ValueError("each arm must turn away from the line axis")
    trim = radius * chord / diagonal
    if trim >= hypot(*vector):
        raise ValueError("arm too short for arm_bend_radius")
    return arm, trim


def ladder_fed_doublet(
    minus_tip,
    plus_tip,
    *,
    feed,
    line_vector,
    radius,
    arm_bend_radius,
    feed_bend_radius,
    drive_span=None,
    arm_panels=18,
    line_panels=24,
    bend_panels=3,
    drive_panels=4,
    lead_panels=2,
    grading=3,
    m=1,
) -> LadderFedDoublet:
    """Build a doublet with straight parallel feeder legs and four circular bends.

    All dimensions are fixed in metres. Give the two arm tips and the
    corresponding feed corners in (minus, plus) order. Adding line_vector
    to each feed corner gives the corner at its arm. These are intersections
    of straight axes before rounding. The feed span must be perpendicular
    to line_vector. Both bend radii refer to the wire centerline.

    Apply one peak volt on continuous metal from minus toward plus.
    By default the voltage acts over the full straight part between
    the feed bends, center spacing minus twice feed_bend_radius. Use
    drive_span for a shorter centered span. Set voltage= on the solve
    to scale the drive.

    Choose even counts per straight arm and per straight feeder leg.
    A grading exponent greater than one places more cuts near both ends
    of each run. Use grading=1 for uniform cuts. bend_panels is per arc,
    drive_panels covers the driven span and lead_panels applies to each
    remaining lead, if any. Set m for the highest angular order retained
    around the wire.
    """
    ends = mesh.coordinates(feed, name="feed")
    if ends.shape != (2, 3):
        raise ValueError("feed requires two Cartesian corners in minus, plus order")
    line = round._point(line_vector, "line_vector")
    up = round._unit(line, "line_vector")
    separation = ends[1] - ends[0]
    drive = round._unit(separation, "feed separation")
    spacing = hypot(*separation)
    # Subtracting two world positions loses accuracy on the scale of
    # the positions, even when the feed itself spans a few millimetres.
    tol = 8 * np.finfo(float).eps * max(spacing, np.abs(ends).max())
    if abs(up @ separation) > tol:
        raise ValueError("feed separation must be perpendicular to line_vector")
    top = round._number(arm_bend_radius, "arm_bend_radius")
    bottom = round._number(feed_bend_radius, "feed_bend_radius")
    span = spacing - 2 * bottom
    if span <= 0:
        raise ValueError("feed separation must exceed twice feed_bend_radius")
    lead = 0.0
    if drive_span is not None:
        width = round._number(drive_span, "drive_span")
        # A full-width drive can differ by a few ulps when expressed
        # independently of the wire positions. Avoid spurious tiny leads.
        if width > span + tol:
            raise ValueError("drive_span must fit between the two feed bends")
        if width < span - tol:
            lead, span = (span - width) / 2, width
    start = round._point(minus_tip, "minus_tip")
    end = round._point(plus_tip, "plus_tip")
    a, b = ends + line
    minus, minus_trim = _arm(start - a, up, top)
    plus, plus_trim = _arm(end - b, up, top)
    length = hypot(*line) - bottom
    if max(minus_trim, plus_trim) >= length:
        raise ValueError("line too short for the specified bends")

    arms = round._count(arm_panels, "arm_panels")
    legs = round._count(line_panels, "line_panels")
    leads = round._count(lead_panels, "lead_panels")
    if arms % 2 or legs % 2:
        raise ValueError("use even arm_panels and line_panels to grade both ends equally")
    power = round._number(grading, "grading")
    path = round.Path(start, -minus, first=up)

    def straight(distance, panels):
        path.line(distance / 2, panels // 2, grading=power)
        path.line(distance / 2, panels // 2, grading=-power)

    straight(hypot(*(start - a)) - minus_trim, arms)
    path.arc(top, -up, bend_panels)
    straight(length - minus_trim, legs)
    path.arc(bottom, drive, bend_panels)
    if lead:
        path.line(lead, leads)
    path.line(span, drive_panels, drive=True)
    if lead:
        path.line(lead, leads)
    path.arc(bottom, up, bend_panels)
    straight(length - plus_trim, legs)
    path.arc(top, plus, bend_panels)
    straight(hypot(*(end - b)) - plus_trim, arms)
    port = path.port(radius, m=m)
    return LadderFedDoublet(port.surface, port.drive)
