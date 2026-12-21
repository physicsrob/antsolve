"""Independent, point-by-point calibration of published admittance plots.

All coordinates use the embedded scan at native resolution, zero-based from
the top left. The points below are manual readings. Use --scans to compare
the recorded positions to the actual ink in local pdfimages extractions.
"""

import argparse
import csv
import io
from dataclasses import dataclass
from math import ceil
from pathlib import Path
from statistics import mean

HERE = Path(__file__).parent


@dataclass(frozen=True)
class Scale:
    offset: float
    slope: float
    residual: float

    def __call__(self, p):
        return self.offset + self.slope * p


def scale(ticks):
    """Find the least-squares scale and largest discrepancy at a tick."""
    p0, u0 = map(mean, zip(*ticks))
    slope = sum((p - p0) * (u - u0) for p, u in ticks) / sum((p - p0) ** 2 for p, _ in ticks)
    offset = u0 - slope * p0
    return Scale(offset, slope, max(abs(offset + slope * p - u) for p, u in ticks))


@dataclass(frozen=True)
class Plot:
    origin: tuple[int, int]
    x: Scale
    y: Scale
    tilt_x: float
    tilt_y: float
    px: float

    def read(self, i, j):
        # Straighten the sloping axes before assigning physical units.
        return self.x(i + j * self.tilt_x), self.y(j - i * self.tilt_y)

    def bounds(self):
        return tuple(
            s.residual + self.px * abs(s.slope) * (1 + abs(t))
            for s, t in [(self.x, self.tilt_x), (self.y, self.tilt_y)]
        )


def jiao():
    # Figure 7. Paired ticks on all four edges constrain both small scan tilts.
    top = (99, 222, 343, 464, 586, 707, 828, 949)
    bottom = (97, 218, 340, 461, 582, 703, 825, 947)
    left = (135, 263, 392, 521, 650)
    right = (136, 265, 393, 522, 651)
    tilt_x = mean(a - b for a, b in zip(top, bottom)) / 670
    tilt_y = mean(b - a for a, b in zip(left, right)) / 850
    x = scale(
        [
            (i + tilt_x * j, k / 10)
            for row, j in [(top, 58), (bottom, 727)]
            for k, i in enumerate(row, 1)
        ]
    )
    y = scale(
        [
            (j - tilt_y * i, 15 - 5 * k)
            for col, i in [(left, 98), (right, 948)]
            for k, j in enumerate(col)
        ]
    )
    return Plot((1160, 1850), x, y, tilt_x, tilt_y, 2)


def burke(component):
    # Figure 14 in AGARD-LS-165. The B frame leans to the left at the top.
    if component == "G":
        origin = (490, 440)
        bottom = (47, 117, 188, 259, 330, 400, 472, 543, 613)
        left = (113, 187, 258, 330, 400, 474, 547, 617, 688)
        high, tilt_x = 16, -1 / 651
    else:
        origin = (1280, 440)
        bottom = (41, 111, 184, 254, 329, 398, 469, 542, 611)
        left = (74, 147, 218, 290, 363, 434, 508, 581, 653)
        high, tilt_x = 10, -2 / 651
    x = scale([(i + tilt_x * 688, k / 10) for k, i in enumerate(bottom)])
    y = scale([(j, high - 2 * k) for k, j in enumerate(left)])
    return Plot(origin, x, y, tilt_x, 0, 2)


def miller_burke(component):
    # Figure 10. The bottom and left edges have ticks. Use the two parallel
    # frames for the inclination of each axis, independently in the two plots.
    if component == "G":
        origin = (600, 425)
        bottom = (44, 170, 297, 423, 549, 675, 800, 926, 1048)
        left = (191, 321, 446, 571, 695, 824, 954, 1078, 1203)
        u, v, high, tilt_x, tilt_y = 1203, 44, 16, 31 / 1142, 28.5 / 1003
    else:
        origin = (2000, 475)
        bottom = (36, 161, 287, 410, 543, 667, 793, 921, 1040)
        left = (115, 242, 367, 494, 622, 747, 878, 1005, 1132)
        u, v, high, tilt_x, tilt_y = 1194, 36, 10, 23 / 1144, 29 / 1003
    x = scale([(i + tilt_x * (u + tilt_y * (i - v)), k / 10) for k, i in enumerate(bottom)])
    y = scale([(j - tilt_y * (v + tilt_x * (u - j)), high - 2 * k) for k, j in enumerate(left)])
    return Plot(origin, x, y, tilt_x, tilt_y, 4)


# Read the neighbourhood of the first B zero. Where a star overlaps a curve
# use the horizontal and vertical strokes to locate its centre. Omit the
# unresolved pair of stars near (483,258) rather than inferring their order.
JIAO = {
    "G": [
        (350, 515),
        (390, 505),
        (437, 462),
        (455, 402),
        (497, 115),
        (510, 138),
        (522, 191),
        (542, 326),
        (562, 386),
        (601, 451),
        (645, 480),
        (688, 495),
    ],
    "B": [
        (355, 424),
        (395, 387),
        (442, 320),
        (465, 277),
        (498, 389),
        (507, 523),
        (520, 615),
        (541, 647),
        (565, 636),
        (605, 615),
        (649, 580),
        (691, 565),
    ],
}

# Solid dots only. The NEC results are crosses. A possible dot directly on
# the top cross in G cannot be assigned unambiguously at this resolution.
BURKE = {
    "G": [
        (285, 664),
        (312, 606),
        (323, 521),
        (334, 326),
        (344, 126),
        (352, 159),
        (359, 232),
        (370, 415),
        (383, 500),
        (407, 592),
    ],
    "B": [
        (211, 362),
        (236, 337),
        (261, 300),
        (283, 251),
        (309, 158),
        (319, 97),
        (331, 70),
        (341, 253),
        (347, 435),
        (357, 564),
        (369, 608),
        (382, 593),
        (406, 565),
        (431, 514),
        (456, 495),
    ],
}

MILLER_BURKE = {
    "G": [
        (469, 1172),
        (520, 1071),
        (544, 923),
        (572, 580),
        (602, 230),
        (614, 285),
        (622, 417),
        (634, 737),
        (651, 888),
        (691, 1051),
    ],
    "B": [
        (394, 584),
        (439, 522),
        (481, 433),
        (529, 274),
        (550, 168),
        (573, 119),
        (584, 441),
        (586, 762),
        (596, 988),
        (618, 1067),
        (641, 1042),
        (684, 992),
        (730, 904),
        (774, 873),
    ],
}


# Direct picks on the solid and dashed FVTD curves. Use coordinates lying
# on ink, including the descending B trace on either side of the near-zero
# measurement. Interpolate neither the obscured line nor the spaces in dashes.
TIME_DOMAIN = {
    "G": [(461, 299), (498, 123), (512, 155), (537, 286), (560, 366)],
    "B": [(465, 290), (499, 505), (501, 522), (511, 603), (542, 673), (560, 666)],
}


def check_scan(filename, plots, points):
    """Check centres against the shapes visible in unscaled binary images."""
    with filename.open("rb") as f:
        if f.readline().strip() != b"P4":
            raise ValueError("Expected binary PBM from pdfimages")
        width, height = map(int, f.readline().split())
        bits = f.read()
    stride = (width + 7) // 8
    if len(bits) != height * stride:
        raise ValueError("Truncated scan")
    stars = width == 2305
    for component, coords in points.items():
        plot = plots[component]
        ox, oy = plot.origin

        def ink(i, j):
            x, y = ox + i, oy + j
            return bool(bits[y * stride + x // 8] & (128 >> (x % 8)))

        # Compare each star to the isolated key symbol. For the older scan,
        # compare to a filled ellipse with both diameters read off the dots.
        if stars:
            template = [
                (i, j, 1 if ink(656 + i, 133 + j) else -0.5)
                for i in range(-9, 10)
                for j in range(-9, 10)
            ]
        elif width == 2560:
            template = [
                (i, j, 1 if i * i + j * j <= 49 else -0.6)
                for i in range(-9, 10)
                for j in range(-9, 10)
            ]
        else:
            template = [
                (i, j, 1 if i * i * 1.2 + j * j <= 155 else -0.65)
                for i in range(-16, 17)
                for j in range(-16, 17)
            ]
        total = sum(t for _, _, t in template if t > 0)

        def score(i, j):
            return sum(t for x, y, t in template if ink(i + x, j + y)) / total

        shifts = []
        for i, j in coords:
            best, di, dj = max(
                (score(i + x, j + y), x, y) for x in range(-5, 6) for y in range(-5, 6)
            )
            shifts.append(max(abs(di), abs(dj)))
            if best < 0.5 or shifts[-1] > plot.px:
                raise ValueError(f"Check {filename} {component} marker near {(i, j)}")
        print(filename.name, component, "max marker shift", max(shifts), "px")
        if stars:
            for i, j in TIME_DOMAIN[component]:
                if not ink(i, j):
                    raise ValueError(f"Check {component} trace at {(i, j)}")


def table(plots, points, source):
    out = io.StringIO()
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(("source", "component", "length_over_lambda", "read_mS", "dx", "dy_mS"))
    for component, coords in points.items():
        plot = plots[component]
        dx, dy = plot.bounds()
        for i, j in coords:
            u, v = plot.read(i, j)
            # Include coordinate rounding and round bounds outward.
            xu = ceil(dx * 1e5 + 0.5) / 1e5
            yu = ceil(dy * 1e3 + 0.5) / 1e3
            writer.writerow((source, component, f"{u:.5f}", f"{v:.3f}", f"{xu:.5f}", f"{yu:.3f}"))
    return out.getvalue()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="replace committed tables")
    parser.add_argument("--scans", type=Path, help="check against local PBM extractions")
    args = parser.parse_args()
    for name, plots, points in [
        ("jiao", {c: jiao() for c in "GB"}, JIAO),
        ("burke", {c: burke(c) for c in "GB"}, BURKE),
        ("miller_burke", {c: miller_burke(c) for c in "GB"}, MILLER_BURKE),
        ("trace", {c: jiao() for c in "GB"}, TIME_DOMAIN),
    ]:
        source = "time domain" if points is TIME_DOMAIN else "measurement"
        data = table(plots, points, source)
        if args.scans and points is not TIME_DOMAIN:
            filename = {
                "jiao": "jiao-000.pbm",
                "burke": "agard-000.pbm",
                "miller_burke": "6257171-000.pbm",
            }[name]
            check_scan(args.scans / filename, plots, points)
        path = HERE / (name + ".csv")
        if args.write:
            path.write_text(data)
        elif path.read_text() != data:
            raise ValueError(f"Out-of-date data in {path}")
        print(name, len(data.splitlines()) - 1, "samples")


if __name__ == "__main__":
    main()
