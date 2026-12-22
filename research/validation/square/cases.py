"""Height selections for recording and replaying the square screen study."""

CONTROLS = (74, 295, 803)
ALL_HEIGHTS = ("square", "coarse", "coarse_disk")
ARCHIVED = ALL_HEIGHTS + ("cap", "cap_disk", "coarse_rule", "fine", "disk")
CASES = ARCHIVED + ("quadrature", "rings")


def heights(case, table):
    if case in ALL_HEIGHTS:
        return table
    if case == "fine":
        return (243,)  # Largest impedance change from coarse to nominal.
    if case in ("coarse_rule", "disk"):
        return (295,)  # Largest resistance difference between the two rims.
    return CONTROLS
