"""Test which two-port definitions fit the printed terminal currents and voltages."""

from decimal import Decimal
import json
import math

from . import EVIDENCE

GROUPS = ("NT", "TL", "TX", "NT+TL", "NT+TX")


def admittance(group, mhz):
    """The three fixed components in the fixture bank, at the stated frequency."""
    if group not in GROUPS:
        raise ValueError("unknown two-port")
    y11, y12, y22 = 0j, 0j, 0j
    if "NT" in group:
        y11, y12, y22 = 0.020 + 0.005j, -0.010 - 0.002j, 0.015 + 0.001j
    if group != "NT":
        # Same length and impedance on both lines. Crossing reverses the mutual terms.
        angle = 6.283185308 * 0.35 * mhz / 299.8
        mutual = 1j / (50 * math.sin(angle))
        y11 -= mutual * math.cos(angle)
        y22 -= mutual * math.cos(angle)
        y12 += -mutual if "TX" in group else mutual
    return ((y11, y12), (y12, y22))


def _rounding(pair):
    """Maximum complex displacement from rounding a pair to six significant digits."""
    return math.hypot(*(0.5 * 10 ** (Decimal(str(x)).adjusted() - 5) if x else 0 for x in pair))


def residual(solve, group):
    """Return worst node mismatch in A and worst fraction of the print envelope."""
    ports = sorted(solve["terminals"])
    if [r[1] for r in ports] != [4, 11]:
        raise ValueError("expected two network ports")
    feed = solve["feed"]
    volts = [r[2:4] for r in ports]
    errors = []
    for port, row in zip(ports, admittance(group, solve["mhz"]), strict=True):
        source = feed[4:6] if feed and feed[1] == port[1] else (0, 0)
        wire = port[4:6]
        net = sum(y * complex(*v) for y, v in zip(row, volts))
        delta = abs(complex(*wire) + net - complex(*source))
        bound = _rounding(wire) + _rounding(source)
        bound += sum(abs(y) * _rounding(v) for y, v in zip(row, volts))
        if not bound:
            raise ValueError("zero terminal fields cannot distinguish these groups")
        errors.append((delta, delta / bound))
    return tuple(map(max, zip(*errors)))


def identify(solve):
    fits = [group for group in GROUPS if residual(solve, group)[1] <= 1]
    if len(fits) != 1:
        raise ValueError(f"expected one consistent group, got {fits}")
    return fits[0]


if __name__ == "__main__":
    for record in map(json.loads, EVIDENCE.read_text("ascii").splitlines()):
        for event in record["events"]:
            if event.get("terminals"):
                shown = "+".join(sorted(event["definitions"]))
                fit = identify(event)
                if fit != shown:
                    print(
                        record["program"],
                        record["case"],
                        "card",
                        event["card"],
                        f"{shown} {residual(event, shown)[0]:.4g} A",
                        f"{fit} {residual(event, fit)[0]:.4g} A",
                    )
