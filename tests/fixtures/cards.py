"""Render short NEC fixtures independently of the input reader."""

GEOMETRY = set("GA GC GE GF GM GP GR GS GW GX GH SP SC SM".split())


def record(line, fixed):
    """Serialize only these literal probe expressions without numeric rounding."""
    card, *tokens = line.split()
    n = 2 if card in GEOMETRY else 4
    integers = tokens[:n]
    reals = [v if "." in v else v + "." for v in tokens[n:]]
    if len(tokens) > (9 if n == 2 else 10) or any(len(v) > 19 for v in tokens):
        raise ValueError(line)
    if fixed:
        # The 1981 fixed format starts both card types with an I3 field.
        widths = [3] + [5] * (n - 1)
        widths.extend([10] * (7 if n == 2 else 6))
        pairs = list(zip(integers + reals, widths[: len(tokens)], strict=True))
        if any(len(v) > w for v, w in pairs):
            raise ValueError(line)
        output = card + "".join(v.rjust(w) for v, w in pairs)
    else:
        output = " ".join([card, *integers, *reals])
    if not fixed and len(output) > 79:
        raise ValueError(line)
    return output


def card(code, ints, *values):
    fields = f"{ints[0]:3d}" + "".join(f"{i:5d}" for i in ints[1:])
    # Keep a decimal point and end before column 80 in both input dialects.
    return code + fields + "".join(f"{v:10.5f}" for v in values).rstrip("0")
