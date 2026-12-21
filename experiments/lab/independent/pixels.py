"""Check selected coordinates against locally extracted native rasters."""

from math import ceil, floor
from statistics import median

from .study import AGARD, MARKS, QEX, X_TICKS, burke, qex, scale


def qex_pixels(path):
    magic, dimensions, limit, data = path.read_bytes().split(b"\n", 3)
    if (magic, dimensions, limit) != (b"P6", b"336 252", b"255") or len(data) != 336 * 252 * 3:
        raise ValueError(f"Expected native pdfimages PPM at {path}")

    def pixel(u, v):
        k = (v * 336 + u) * 3
        red, green, blue = data[k : k + 3]
        return (red + green + blue) / 3, blue - red

    return pixel


def weighted(points):
    return sum(x * w for x, w in points) / sum(w for _, w in points)


def tick_errors(pixel, fig):
    # Take medians along lines to suppress the much shorter traces and symbols.
    def xs(u):
        return median(pixel(u, v)[0] for v in range(18, 205))

    def ys(v):
        return median(pixel(u, v)[0] for u in range(46, 316))

    component, ticks, _, _ = QEX[fig]
    for profile, positions in ((xs, X_TICKS[component]), (ys, ticks)):
        for x in positions:
            cells = [(u, max(235 - profile(u), 0)) for u in range(round(x) - 2, round(x) + 3)]
            yield abs(weighted(cells) - x)


def marker_errors(pixel, fig):
    # Vary both the blue-excess cutoff and the aperture, in native pixels.
    for _, x, y in MARKS[fig]["OSU"]:
        for radius, cutoff in ((2, 5), (2, 15), (3, 8), (2, 25)):
            samples = []
            for u in range(round(x) - radius, round(x) + radius + 1):
                for v in range(round(y) - radius, round(y) + radius + 1):
                    gray, blue = pixel(u, v)
                    samples.append((u, v, max(235 - gray, 0) * max(blue - cutoff, 0)))
            for axis, expected in enumerate((x, y)):
                yield abs(weighted([(s[axis], s[2]) for s in samples]) - expected)


def trace_crossings(pixel, fig):
    """Fit x(y) on the steep descending trace with several masks for JPEG bleed."""
    u, v = {5: (185, 133), 7: (210, 113)}[fig]
    for radius in (10, 15, 20):
        for light, color in ((170, 10), (140, 0), (95, 8), (180, -12)):
            points = []
            for j in range(v - radius, v + radius + 1):
                candidates = []
                for i in range(u - 5, u + 5):
                    gray, blue = pixel(i, j)
                    if gray < light and blue < color:
                        candidates.append((i, 195 - gray))
                if candidates:
                    points.append((j, weighted(candidates)))
            if len(points) < 5:
                raise ValueError("too little visible ink near the crossing")
            yield scale(points)(v)


def shoulders(pixel):
    # Within the combined ±3 pixel horizontal allowance, find the first visible
    # non-blue stroke below each symbol. Exclude the two horizontal grid lines.
    for label, u, v in MARKS[5]["OSU"]:
        if label not in ("negative_1", "negative_2"):
            continue
        for threshold in (120, 145, 160):
            first = min(
                j
                for i in range(ceil(u - 3), floor(u + 3) + 1)
                for j in range(ceil(v), 201)
                if j not in (171, 191)
                for gray, blue in [pixel(i, j)]
                if gray < threshold and blue < 20
            )
            yield first - v


def agard(path):
    magic, dimensions, bits = path.read_bytes().split(b"\n", 2)
    if (magic, dimensions) != (b"P4", b"2560 3328") or len(bits) != 320 * 3328:
        raise ValueError("Expected AGARD page 53 native PBM")

    def ink(component, i, j):
        x, y = origins[component]
        pos = x + i
        return bool(bits[(y + j) * 320 + pos // 8] & (128 >> (pos % 8)))

    origins = {part: burke(part).origin for part in "GB"}
    # Cross from the key at the left of the conductance graph.
    symbol = [
        (i, j, 1 if ink("G", 151 + i, 64 + j) else -0.5)
        for i in range(-9, 10)
        for j in range(-9, 10)
    ]
    for part, source, feature, u, v in AGARD:
        if source != "NEC":
            continue
        score, dx, dy = max(
            (sum(t for i, j, t in symbol if ink(part, round(u) + x + i, round(v) + y + j)), x, y)
            for x in range(-5, 6)
            for y in range(-5, 6)
        )
        if score <= 0 or max(abs(dx), abs(dy)) > 3:
            raise ValueError(f"Check AGARD cross {part} {feature}")
        print(f"AGARD cross {part} {feature} shift {dx} {dy} px")

    # Follow only the thin continuous stroke to avoid the zero-adjacent OSU dot.
    rows = []
    for j in range(406, 462):
        line = [i for i in range(333, 356) if ink("B", i, j)]
        if 3 <= len(line) <= 6:
            rows.append((j, median(line)))
    pos = scale(rows)(434)
    if abs(pos - 343) > 3:
        raise ValueError("Check AGARD continuous line")
    print(f"AGARD continuous B trace at local row 434, column {pos:.1f}")


def inspect(directory):
    for fig, index in ((4, 2), (5, 3), (6, 0), (7, 1)):
        pixel = qex_pixels(directory / f"q-{index:03}.ppm")
        grid = max(tick_errors(pixel, fig))
        blue = max(marker_errors(pixel, fig))
        print(f"QEX {fig} max grid shift {grid:.2f} px, marker shift {blue:.2f} px")
        if grid > 0.5 or blue > 1.5:
            raise ValueError(f"Check Fig. {fig} registration")
        if fig in (5, 7):
            centers = list(trace_crossings(pixel, fig))
            u = next(x for feature, x, _ in MARKS[fig]["trace"] if feature == "zero")
            if max(abs(x - u) for x in centers) > 1.5:
                raise ValueError(f"Check Fig. {fig} zero")
            print(f"Fitted columns {min(centers):.2f} to {max(centers):.2f}")
        if fig == 5:
            separation = min(shoulders(pixel))
            if separation <= 2 * qex(5).px:
                raise ValueError("High-side displacement unresolved")
            print(f"Minimum symbol-to-stroke vertical distance {separation:.1f} px")
    agard(directory / "agard-000.pbm")
