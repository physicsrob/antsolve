"""Ordinary CP decks with different order, spacing and feed declarations."""

from .cards import record


def probes(printed):
    """Two to five dipoles. Each job ends at the last drive in the CP list."""
    pair = ((1, 6), (2, 6))
    for name, spacing, ports in (
        ("pair", 0.2, pair),
        ("weak", 3.0, pair),
        ("strong", 0.05, pair),
        ("reverse", 0.2, pair[::-1]),
        ("absolute", 0.2, ((0, 6), (0, 17))),
        ("three", 0.2, ((1, 6), (3, 6), (2, 6))),
        ("five", 0.17, ((1, 6), (2, 6), (3, 6), (4, 6), (5, 6))),
    ):
        # A wavelength other than one catches missing WLAM factors in CUR.
        wavelength = 2.0 if name == "absolute" else 1.0
        cards = []
        for i in range(len(ports)):
            x = round(i * spacing, 2) * wavelength
            z = round(0.25 - 0.01 * i, 2) * wavelength
            cards.append(("GW", i + 1, 11, x, 0, -z, x, 0, z, 0.001 * wavelength))
        cards.extend([("GE", 0), ("FR", 0, 1, 0, 0, 299.8 / wavelength, 0)])
        for i in range(0, len(ports), 2):
            # PT and PQ leave the current CP declaration group open.
            if name == "five" and i:
                cards.append(("PT", -2) if i == 2 else ("PQ", -1))
            other = ports[i + 1] if i + 1 < len(ports) else (0, 0)
            cards.append(("CP", *ports[i], *other))
        for i, (tag, ordinal) in enumerate(ports):
            voltage = (1.0, 0.25) if i % 2 == 0 else (-0.4, 0.75)
            cards.extend([("EX", 0, tag, ordinal, 0, *voltage), ("XQ", 0)])
        cards.append(("EN",))

        def render(row):
            fields = [f"{v:.8g}" if isinstance(v, float) else str(v) for v in row]
            return record(" ".join(fields), printed)

        lines = [render(row) for row in cards]
        text = "\n".join([f"CM {name}", "CE", *lines]) + "\n"
        yield name, text.encode("ascii")
