"""Read Peters and Richmond's measured dots from their 1982 Figures 8 and 9."""

import argparse
from pathlib import Path
from statistics import mean

from experiments.lab.fixture import check
from experiments.lab.fixture.read_plots import Plot, scale, table

HERE = Path(__file__).parent

# Local (column, row) in the native pdfimages bitmaps, offset by Plot.origin.
# Read G and B independently. Where a marker merges into the calculated line,
# use its exposed rim to judge the centre, as for B near the zero crossing.
MEASURED = {
    "G": [
        (382, 689),
        (407, 633),
        (418, 555),
        (433, 367),
        (442, 178),
        (450, 208),
        (456, 279),
        (466, 454),
        (478, 534),
        (499, 618),
        (525, 656),
        (548, 676),
        (570, 685),
        (593, 689),
        (616, 691),
        (642, 694),
    ],
    "B": [
        (206, 375),
        (225, 365),
        (245, 356),
        (261, 346),
        (281, 333),
        (301, 316),
        (319, 290),
        (337, 251),
        (358, 180),
        (368, 134),
        (377, 113),
        (383, 251),
        (387, 391),
        (392, 486),
        (401, 521),
        (412, 509),
        (430, 487),
        (450, 451),
        (469, 434),
        (488, 417),
        (507, 410),
        (525, 400),
        (545, 397),
        (563, 393),
    ],
}


def calibrate(component):
    """Correct scan shear using opposing major ticks on all four sides."""
    if component == "G":
        origin = (1210, 2010)
        top = (157, 225.5, 292.5, 361.5, 429.5, 499.5, 569, 637.5, 707.5)
        bottom = (152, 220.5, 288.5, 357, 425.5, 494.5, 563.5, 632, 701.5)
        left = (93.5, 163.5, 233.5, 302.5, 370.5, 439.5, 508.5, 576.5, 644.5, 712)
        right = (93.5, 163.5, 233.5, 302.5, 371, 440.5, 509.5, 578.5, 645.5, 712.5)
        x_rows, y_cols, high = (113, 701), (169, 680), 18
    else:
        origin = (525, 2140)
        top = (152, 208, 262.5, 316.5, 373.5, 429.5, 483.5, 538.5, 595)
        bottom = (149, 203.5, 259.5, 313.5, 368.5, 424.5, 479.5, 535.5, 591.5)
        left = (116, 171.5, 226, 280.5, 335.5, 389.5, 444.5, 499, 554)
        right = (118, 174, 228, 283.5, 338.5, 392.5, 447.5, 501.5, 558)
        x_rows, y_cols, high = (108, 571), (172, 572), 10
    tilt_x = mean(a - b for a, b in zip(top, bottom)) / (x_rows[1] - x_rows[0])
    tilt_y = mean(b - a for a, b in zip(left, right)) / (y_cols[1] - y_cols[0])
    x = scale(
        [
            (u + v * tilt_x, i / 10)
            for v, row in zip(x_rows, (top, bottom))
            for i, u in enumerate(row)
        ]
    )
    y = scale(
        [
            (v - u * tilt_y, high - 2 * i)
            for u, col in zip(y_cols, (left, right))
            for i, v in enumerate(col)
        ]
    )
    return Plot(origin, x, y, tilt_x, tilt_y, 2)


def verify(path, component, plot):
    """Check dot centres against ink in the two unscaled pdfimages scans."""
    with path.open("rb") as file:
        if file.readline().strip() != b"P4":
            raise ValueError(f"Expected a binary PBM at {path}")
        width, height = map(int, file.readline().split())
        data = file.read()
    expected = (2560 if component == "G" else 2592, 3328)
    if (width, height) != expected or len(data) * 8 != width * height:
        raise ValueError(f"Expected native raster of size {expected} at {path}")
    ox, oy = plot.origin

    def ink(i, j):
        x, y = ox + i, oy + j
        return bool(data[y * (width // 8) + x // 8] & (128 >> (x % 8)))

    # Compare to a filled dot, penalising strokes outside it. Read sizes
    # from the G legend and the detached B markers beyond resonance.
    radius = 6 if component == "G" else 5.5
    mask = [
        (i, j, 1 if i * i + j * j <= radius**2 else -0.55)
        for i in range(-8, 9)
        for j in range(-8, 9)
    ]
    total = sum(max(t, 0) for _, _, t in mask)
    scores, shifts = [], []
    for u, v in MEASURED[component]:
        window = [[ink(u + i, v + j) for i in range(-13, 14)] for j in range(-13, 14)]

        def score(i, j, window=window):
            return (
                sum(t for di, dj, t in mask if window[13 + j + dj][13 + i + di]) / total
            )

        best, di, dj = max(
            (score(i, j), i, j) for i in range(-5, 6) for j in range(-5, 6)
        )
        scores.append(best)
        shifts.append(max(abs(di), abs(dj)))
        if best < 0.5 or shifts[-1] > plot.px:
            raise ValueError(f"Check {component} marker near {(u, v)}")
    print(f"{component} min score {min(scores):.3f}, max shift {max(shifts)} px")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scans", type=Path, help="check local PBM extractions")
    parser.add_argument("--write", action="store_true", help="replace the table")
    args = parser.parse_args()
    plots = {c: calibrate(c) for c in "GB"}
    if args.scans:
        for i, (component, plot) in enumerate(plots.items()):
            verify(args.scans / f"peters-{i:03d}.pbm", component, plot)
    data = table(plots, MEASURED, "measurement")
    path = HERE / "peters_richmond.csv"
    if args.write:
        path.write_text(data)
    elif path.read_text() != data:
        raise ValueError(f"Out-of-date data in {path}")

    samples = check.read(path)
    zero, lo, hi = check.zero(samples)
    mhz = check.MHZ_PER_UNIT
    print(
        f"{len(samples)} points. B zero {zero:.5f} [{lo:.5f}, {hi:.5f}], "
        f"{zero * mhz:.2f} MHz [{lo * mhz:.2f}, {hi * mhz:.2f}]"
    )
    # The same sequence of visible marks around the peak. Take the
    # corresponding G and B runs in order, without shifting either graph.
    common = [
        p
        for p in samples
        if (p.part == "G" and p.x < 0.52) or (p.part == "B" and 0.22 < p.x < 0.60)
    ]
    later = check.read(check.HERE / "burke.csv")
    check.check_pairs("1982 vs 1989", zip(common, later, strict=True))


if __name__ == "__main__":
    main()
