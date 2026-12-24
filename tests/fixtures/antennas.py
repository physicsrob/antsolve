"""Example layouts in metres. Each returns named conductors and one voltage rise."""

from antsolve.design.physical import Point, Voltage, scalar, wire


def _positive(name, value):
    value = scalar(value)
    if value.detach().item() <= 0:
        raise ValueError(f"{name} must be positive")
    return value


def _driven(x, length, width):
    """Centered vertical element, including a fixed active span along +z."""
    half = _positive("length", length) / 2
    if half.detach().item() <= width / 2:
        raise ValueError("element length must exceed the drive width")
    a = Point(x, 0, -width / 2)
    b = Point(x, 0, width / 2)
    lower = wire(Point(x, 0, -half), a, radius=0.001)
    upper = wire(b, Point(x, 0, half), radius=0.001)
    return lower, upper, Voltage(a, b)


def dipole(length=0.50):
    """Tip-to-tip length includes the original 0.50/21 m drive."""
    lower, upper, source = _driven(0, length, 0.50 / 21)
    return {"lower": lower, "upper": upper}, source


def yagi(reflector=0.52, director=0.45, spacing=0.2):
    """Three vertical elements with equal adjacent spacing along +x."""
    spacing = _positive("spacing", spacing)
    back = _positive("reflector", reflector) / 2
    front = _positive("director", director) / 2
    x = 2 * spacing
    lower, upper, source = _driven(spacing, 0.49, 0.49 / 21)
    wires = {
        "reflector": wire(Point(0, 0, -back), Point(0, 0, back), radius=0.001),
        "lower": lower,
        "upper": upper,
        "director": wire(Point(x, 0, -front), Point(x, 0, front), radius=0.001),
    }
    return wires, source


def doublet(arm=10.0, guide_x=3.0):
    """Two separate feeders from the shack to the inner ends of the arms."""
    arm = _positive("arm", arm)
    guide_x = scalar(guide_x)

    def pair(x, z):
        return Point(x, -0.05, z), Point(x, 0.05, z)

    a, b = pair(3.0, 2.0)
    ga, gb = pair(guide_x, 11.0)
    left, right = pair(0.0, 15.0)
    wires = {
        "line_a": wire(a, ga, left, radius=0.001),
        "line_b": wire(b, gb, right, radius=0.001),
        "left": wire(left, Point(-arm, -0.05, 15.0), radius=0.001),
        "right": wire(right, Point(arm, 0.05, 15.0), radius=0.001),
    }
    return wires, Voltage(a, b)


def _doublet():
    a, b = Point(0, -0.025, 1), Point(0, 0.025, 1)
    left, right = Point(0, -0.025, 15), Point(0, 0.025, 15)
    wires = {
        "left": wire(left, Point(-10, -0.025, 15), radius=0.001),
        "right": wire(right, Point(10, 0.025, 15), radius=0.001),
        "line_a": wire(a, left, radius=0.001),
        "line_b": wire(b, right, radius=0.001),
    }
    return wires, Voltage(a, b)


F0 = 299_792_458
