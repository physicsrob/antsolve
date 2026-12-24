"""Source cards for published antenna models in the study and its archives."""


def comments(*lines):
    """Keep all credit text within the 76 columns echoed after the CM opcode."""
    for text in lines:
        if not text.isascii() or not text.isprintable() or not 1 <= len(text) <= 75:
            raise ValueError(f"invalid NEC credit line {text!r}")
    return "".join(f"CM {text}\n" for text in lines)


def benchmark(name):
    """Return the same credit for free and fixed versions of a model."""
    if name.startswith("cebik_"):
        return comments(
            'Based on "Appreciating EK" by L. B. Cebik, W4RNL.',
            "https://antenna2.github.io/cebik/content/amod/amod81.html",
        )
    if name.startswith("hf_"):
        return comments(
            "Based on the 40 m dipole height sweep by Mike Markowski, AB3AP.",
            "https://udel.edu/~mm/nec5/dipoleHgtSweep.html",
        )
    if name.startswith("NBS_688_"):
        return comments(
            "Based on Yagi Antenna Design by Peter P. Viezbicke, NBS TN 688 (1976).",
            "https://doi.org/10.6028/NBS.TN.688",
        )
    if name.startswith(("manual1_", "manual3_")) or name in ("manual5", "example1"):
        number = name.split("_")[0][-1]
        return comments(
            f"Reconstructed from NEC-2 User's Guide, example {number}, Burke and Poggio.",
            f"https://nec2.org/part_3/examples/ex{number}.html",
        )
    return ""


def original_deck(data, credit, name):
    """Recover the exact pre-credit input, including all original CM and CE cards."""
    prefix = credit.encode("ascii")
    if not data.startswith(prefix):
        raise ValueError(f"missing or incorrect source credit in {name}")
    return data[len(prefix) :]


def historical_bytes(path, credit):
    return original_deck(path.read_bytes(), credit, path)


def historical_benchmark(group, name, data):
    key = "NBS_688_" + name if group == "nbs" else name
    return original_deck(data, benchmark(key), name)
