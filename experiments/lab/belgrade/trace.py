"""Rebuild the experimental marker table for Fig. 5. See reading.md for the source."""

import argparse
import csv
import io
from math import ceil, floor
from pathlib import Path
from statistics import linear_regression

TABLE = Path(__file__).with_name("readings.csv")

# Page 46 ink mask, zero-based pixel centers. The 900 MHz tick merges with a plus.
# Fit pixels as a function of the printed values. Frequency is converted to MHz.
F_TICKS = {400: 539, 500: 681, 600: 821.5, 700: 962, 800: 1107, 1000: 1386.5}
Y_TICKS = {
    -10: 3542,
    -5: 3354,
    0: 3165.5,
    5: 2975,
    10: 2786,
    15: 2598,
    20: 2409,
    25: 2219,
    30: 2032,
    35: 1839.5,
}

# Each key gives the condition, ordinate, marker and ink half-span in pixels.
SERIES = {
    ("bare", "G", "open_circle", 9): (
        (541, 3091),
        (613, 2892),
        (680, 2482),
        (760, 1973),
        (814, 2569),
        (900, 2816),
        (964, 2910),
        (1033, 2963),
        (1105, 2998),
        (1175, 3024),
        (1246, 3038),
    ),
    ("bare", "B", "plus", 12): (
        (538, 2695),
        (619, 2476),
        (676, 2401),
        (750, 3200),
        (819, 3484),
        (896, 3428),
        (963, 3359),
        (1039, 3295),
        (1111, 3243),
        (1177, 3197),
        (1245, 3156),
        (1316, 3112),
        (1388, 3075),
    ),
    ("coated", "G", "filled_circle", 9): (
        (541, 3053),
        (608, 2746),
        (681, 1939),
        (755, 2296),
        (820, 2717),
        (893, 2876),
        (962, 2961),
        (1034, 3000),
        (1105, 3028),
        (1176, 3041),
        (1247, 3056),
        (1315, 3056),
        (1388, 3066),
    ),
    ("coated", "B", "cross", 10): (
        (533, 2591),
        (607, 2370),
        (680, 2616),
        (748, 3534),
        (817, 3455),
        (888, 3389),
        (960, 3305),
        (1030, 3240),
        (1174, 3150),
        (1245, 3107),
        (1316, 3073),
        (1387, 3035),
    ),
}
OVERLAPS = {(1245, 3156), (1388, 3075), (1315, 3056), (1388, 3066)}


def axis(ticks):
    slope, intercept = linear_regression(list(ticks), list(ticks.values()))
    residual = max(abs(px - (slope * label + intercept)) for label, px in ticks.items())
    # Allow the largest tick residual rounded up, plus two pixels for stroke width.
    allowance = ceil(residual) + 2

    def read(px, radius, digits):
        value = (px - intercept) / slope
        margin = (radius + allowance) / abs(slope)
        scale = 10**digits
        return (
            round(value, digits),
            floor((value - margin) * scale) / scale,
            ceil((value + margin) * scale) / scale,
        )

    return read


def render():
    frequency, admittance = axis(F_TICKS), axis(Y_TICKS)
    data = io.StringIO()
    writer = csv.writer(data, lineterminator="\n")
    writer.writerow(
        "condition component x_px y_px f_MHz f_lo_MHz f_hi_MHz Y_mS Y_lo_mS Y_hi_mS "
        "quality symbol".split()
    )
    for (condition, component, symbol, span), points in SERIES.items():
        for x, y in points:
            overlap = (x, y) in OVERLAPS
            radius = span + (7 if overlap else 0)
            writer.writerow(
                (
                    condition,
                    component,
                    x,
                    y,
                    *frequency(x, radius, 1),
                    *admittance(y, radius, 2),
                    "overlap" if overlap else "clear",
                    symbol,
                )
            )
    return data.getvalue().encode("ascii")


def check_mask(path):
    """Probe the original Poppler ink mask at the transcribed ticks and markers."""
    header = b"P4\n3147 4510\n"
    data = path.read_bytes()
    if not data.startswith(header) or len(data) != len(header) + 394 * 4510:
        raise SystemExit("Expected page 46 mask from pdfimages -jp2")

    def ink(x, y):
        # Each PBM row is byte padded. A zero bit marks opaque paper ink.
        byte = data[len(header) + 394 * y + x // 8]
        return (byte & (128 >> (x % 8))) == 0

    if not all(ink(round(x), 3157) for x in F_TICKS.values()) or not all(
        ink(407, round(y)) for y in Y_TICKS.values()
    ):
        raise SystemExit("Missing tick ink")

    cardinal = ((6, 0), (-6, 0), (0, -6), (0, 6))
    diagonal = ((4, 4), (-4, -4), (4, -4), (-4, 4))
    for (_, _, symbol, _), points in SERIES.items():
        for x, y in points:
            center = ink(x, y)
            arms = all(ink(x + dx, y + dy) for dx, dy in cardinal)
            slants = all(ink(x + dx, y + dy) for dx, dy in diagonal)
            expected = (symbol != "open_circle", symbol != "cross", symbol != "plus")
            if (center, arms, slants) != expected:
                raise SystemExit(f"Ink disagrees with {symbol} at {(x, y)}")
    print("Verified tick and marker ink")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="verify the committed CSV")
    parser.add_argument(
        "--mask", type=Path, help="check ink against the page-002.pbm mask"
    )
    args = parser.parse_args()
    if args.mask:
        check_mask(args.mask)
    expected = render()
    if args.check:
        if TABLE.read_bytes() != expected:
            raise SystemExit("readings.csv disagrees with trace.py")
        print(f"Verified {len(expected.splitlines()) - 1} markers")
    else:
        TABLE.write_bytes(expected)


if __name__ == "__main__":
    main()
