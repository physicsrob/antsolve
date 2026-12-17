"""Bounded lexical probes for the historical Fortran readers, using one wire."""

FREE = ("nec2dx", "nec2d")
FIXED = ("nec2dx-i3", "nec2dx-bz", "nec81")
PROFILES = FREE + FIXED


def trials(profile):
    """Yield named, byte-exact single-wire jobs. EX F1 is the main test field."""
    if profile not in PROFILES:
        raise ValueError(profile)
    free = profile in FREE
    gw = "GW 1 7 0. 0. -.25 0. 0. .25 .001"
    prefix = "EX 0 0 4 0"
    if not free:
        tag = "   1" if profile == "nec81" else "  1"
        gw = (
            "GW"
            + tag
            + "    7"
            + "".join(t.rjust(10) for t in ("0.", "0.", "-.25", "0.", "0.", ".25", ".001"))
        )
        prefix = "EX  0    0    4    0"

    def card(token):
        return prefix + (" " + token if free else token.rjust(10))

    def job(ex, wire=gw, comment="CE"):
        return f"{comment}\n{wire}\nGE\n{ex}\nXQ\nEN\n".encode("ascii")

    common = {
        "point": "12.",
        "digits": "12",
        "leading_point": ".12",
        "plus": "+12.",
        "negative": "-12.",
        "zero": "0.",
        "exp_E": "12E-1",
        "exp_D": "12D-1",
        "point_E": "12.E-1",
        "point_D": "12.D-1",
        "lower_e": "12e-1",
        "lower_d": "12.d-1",
        "signed_power": "12-1",
        "point_signed_power": "12.-1",
        "double_point": "1.2.3",
        "inner_blank": "1 2",
        "end_blank": "12 ",
        "inner_blank_point": "1 2.",
        "with_comma": "12.,3.",
        "bang_attached": "12.!hi",
        "bang_after_space": "12. !hi",
    }
    for name, token in common.items():
        yield name, job(card(token))
    yield "omitted", job(prefix)
    yield "lower_EX", job("ex" + card("12.")[2:])
    yield "lower_GW", job(card("12."), "gw" + gw[2:])
    yield "lower_CE", job(card("12."), comment="ce")
    if free:
        for name, ex in {
            "no_gap": "EX0,0,4,0,12.",
            "leading_comma": "EX,0,0,4,0,12.",
            "two_commas": "EX 0,0,4,0,,12.",
            "space_between_commas": "EX 0,0,4,0, ,12.",
            "trailing_comma": "EX 0,0,4,0,12.,",
            "two_trailing": "EX 0,0,4,0,12.,,",
            "comment_comma": "EX 0,0,4,0,12.,!hi",
            "int_dot": "EX 0,0,4.,0,12.",
            "int_fraction": "EX 0,0,4.0,0,12.",
            "tab_split": "EX 0 0 4 0 12.\t3.",
        }.items():
            yield name, job(ex)
    else:
        yield "implicit_radius", job(card("12."), gw[:-4] + " 100")
        tag = " 1 2" if profile == "nec81" else "1 2"
        yield "inner_tag_blank", job(card("12."), "GW" + tag + gw[2 + len(tag) :])
        yield "point_and_padding", job(card("12. "))
        yield "blank_real", job(prefix + " " * 10 + "        3.")
        yield "comma_padding", job(prefix + "       12," + "        3.")
