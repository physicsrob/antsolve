"""Negative control. Pin the common meridian current at the first jacket junction."""

from dataclasses import replace
import json
from pathlib import Path

import numpy as np

from ...assembly.feed.operators import surface
from ...assembly.feed.solve import _solve
from .geometry import EPSILON, RADIUS, START, contours
from .study import PILOT, air_operator, metrics


def pin(air, dielectric):
    # First node of the material loop faces the feed. Delete its single
    # coefficient in both spaces. Reflection also pins the lower arm.
    np.testing.assert_array_equal(dielectric.start[0], [RADIUS, START])
    index = dielectric.J[0].indices.item()
    keep = np.arange(air.size) != index

    def restrict(g):
        return replace(g, J=g.J[:, keep], M=g.M[:, keep], D=g.D[:, keep])

    return restrict(air), restrict(dielectric)


def evaluate():
    air, dielectric = pin(*contours(PILOT))
    outside = air_operator(air)
    result = {}
    for case, eps in (("coated", EPSILON), ("transparent", 1.0)):
        answer = _solve(air, outside, 2 * surface(dielectric, eps))
        result[case] = metrics(air, answer)
    return result


if __name__ == "__main__":
    text = json.dumps(evaluate(), indent=2, allow_nan=False)
    Path(__file__).with_suffix(".json").write_text(text + "\n")
    print(text)
