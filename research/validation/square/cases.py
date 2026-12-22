"""Height selections for recording and replaying the square screen study."""

CONTROLS = (74, 295, 803)
ALL_HEIGHTS = ("square", "coarse", "coarse_disk")
PILOT = ("cap", "cap_disk", "coarse_rule")
CASES = ALL_HEIGHTS + PILOT + ("disk", "fine", "quadrature", "rings")
ARCHIVED = ("square",) + PILOT


def heights(case, table):
    if case in ALL_HEIGHTS:
        return table
    return (295,) if case == "coarse_rule" else CONTROLS
