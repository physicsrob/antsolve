"""Illustrations in the project palette. Numerical curves use the saved ordinates."""

import base64
import html
import math

from .data import box, diameters, dscan, height_models, mmdeg, rows
from .layout import internal, val
from .version import ROOT


def get(r, k="measured"):
    return float(r[k + "_re"])


def pic(name, alt, caption="", cl=""):
    data = (ROOT / "docs" / "figures" / (name + ".svg")).read_bytes()
    source = "data:image/svg+xml;base64," + base64.b64encode(data).decode("ascii")
    return (
        f'<figure class="{cl}"><img src="{source}" alt="{html.escape(alt)}">'
        f"<figcaption>{caption}</figcaption></figure>"
    )


# White-page plots. Exactly one plotted observation per source row, retained at its printed value.
ink = "#10293b"
teal = "#006d67"
orange = "#ad4a1e"
violet = "#6542a5"
slate = "#405b6b"
light = "#c5d7dd"
paper = "#f5f9fa"


def txt(x, y, t, fs=18, c=slate, a="middle", w=400):
    return f'<text x="{x}" y="{y}" font-size="{fs}" fill="{c}" text-anchor="{a}" font-weight="{w}">{html.escape(str(t))}</text>'


def dot(x, y, r=4.7, col=ink):
    return f'<circle cx="{x}" cy="{y}" r="{r}" fill="{col}" stroke="{paper}" stroke-width="1.2"/>'


def line(x, y, v, w, c=light, sw=1.4, dash=""):
    return f'<path d="M{x:.2f} {y:.2f}L{v:.2f} {w:.2f}" stroke="{c}" stroke-width="{sw}" stroke-dasharray="{dash or "none"}" fill="none"/>'


def path(points, c=teal, sw=3.6, dash=""):
    return (
        '<path d="M'
        + "L".join(f"{x:.2f} {y:.2f}" for x, y in points)
        + f'" stroke="{c}" stroke-width="{sw}" stroke-dasharray="{dash or "none"}" fill="none" stroke-linejoin="round" stroke-linecap="round"/>'
    )


def svg(h, content, alt, caption, cl=""):
    return f'<figure class="{cl}"><svg xmlns="http://www.w3.org/2000/svg" width="920" height="{h}" viewBox="0 0 920 {h}" role="img" aria-label="{alt}"><rect width="920" height="{h}" rx="14" fill="{paper}"/><g font-family="Liberation Sans, Arial, sans-serif">{content}</g></svg><figcaption>{caption}</figcaption></figure>'


def legend(y=34, bare=False):
    return (
        dot(124, y - 6, 6.6)
        + txt(141, y, "Measured", 19, ink, "start", 700)
        + line(310, y - 6, 349, y - 6, orange, 4.2, "10 5")
        + txt(
            360,
            y,
            "NEC-2 / OpenNEC" + ("  (bare)" if bare else ""),
            19,
            ink,
            "start",
            700,
        )
        + line(653, y - 6, 694, y - 6, teal, 4.4)
        + txt(707, y, "Antsolve", 19, ink, "start", 700)
    )


def chart(
    x1,
    x2,
    y1,
    y2,
    xx,
    yy,
    xticks,
    yticks,
    series,
    fmtx=str,
    fmty=lambda k: str(k).replace("-", "−"),
    r=5.3,
):
    xx0, xx1 = xx
    yy0, yy1 = yy

    def px(u):
        return x1 + (x2 - x1) * (u - xx0) / (xx1 - xx0)

    def py(v):
        return y2 - (y2 - y1) * (v - yy0) / (yy1 - yy0)

    s = ""
    for y in yticks:
        s += line(
            x1, py(y), x2, py(y), light if y != 0 else "#93afb8", 1.4 if y != 0 else 2.1
        ) + txt(x1 - 12, py(y) + 6, fmty(y), 18, slate, "end")
    for x in xticks:
        s += line(px(x), y2, px(x), y2 + 6, "#9fb8bf", 1.7) + txt(px(x), y2 + 27, fmtx(x))
    styles = [(ink, ""), (orange, "9 6"), (teal, ""), (violet, "2 7")]
    for k in reversed(range(len(series))):
        c, dash = styles[k]
        pts = [(px(u), py(v)) for u, v in series[k]]
        assert all(x1 - 0.01 <= u <= x2 + 0.01 and y1 - 0.01 <= v <= y2 + 0.01 for u, v in pts), (
            min(y for x, y in pts),
            max(y for x, y in pts),
        )
        s += path(pts, c, 3.8, dash) if k else "".join(dot(x, y, r) for x, y in pts)
    return s


h = rows("Hertel", "Feed impedance")
g = rows("Hertel", "Broadside gain")


def mh(r):
    return int(r["case"].split()[0])


def zeros(k):
    y = [float(r[k + "_im"]) for r in h]
    return [
        round(mh(h[i]) - 50 * a / (b - a)) for i, (a, b) in enumerate(zip(y, y[1:])) if a < 0 < b
    ]


def datapairs(rr, fn):
    return [[(mh(a), fn(a, k)) for a in rr] for k in ["measured", "nec2", "default"]]


panel = (
    legend()
    + txt(233, 80, "Broadside gain, linear", 22, ink, "middle", 700)
    + txt(690, 80, "Feed reactance, Ω", 22, ink, "middle", 700)
)
panel += chart(
    58,
    430,
    104,
    300,
    (0.5, 3.75),
    (0, 3.25),
    [0.5, 1, 1.5, 2, 2.5, 3, 3.5],
    [0, 1, 2, 3],
    [[(x / 1000, y) for x, y in z] for z in datapairs(g, get)],
    r=3.4,
) + txt(244, 358, "Frequency, GHz", 19)
panel += chart(
    531,
    877,
    104,
    300,
    (850, 1050),
    (-100, 125),
    [850, 900, 950, 1000, 1050],
    [-100, -50, 0, 50, 100],
    datapairs([r for r in h if 850 <= mh(r) <= 1050], lambda r, k: float(r[k + "_im"])),
    r=6.5,
) + txt(704, 358, "Frequency, MHz", 19)
layout = txt(229, 41, "Laboratory half-loop", 23, ink, "middle", 700) + txt(
    687, 41, "Split block in the full loop", 23, ink, "middle", 700
)


def elevation(cx, full):
    top = 82
    side = 228
    mid = top + 114
    w = side * 2.36 / 3.0225
    h = side * 2.6 / 3.0225
    s = ""
    if full:
        s += f'<rect x="{cx - w / 2}" y="{mid - h / 2}" width="{w}" height="{h}" rx="2" fill="#c3e2dd" stroke="{teal}" stroke-width="2.1"/>'
        s += path(
            [
                (cx + 114, mid - 9),
                (cx + 114, top),
                (cx - 114, top),
                (cx - 114, top + side),
                (cx + 114, top + side),
                (cx + 114, mid + 9),
            ],
            ink,
            5.5,
        )
        s += f'<rect x="{cx}" y="{mid - h / 2 + 1}" width="{w / 2 - 1}" height="{h - 2}" fill="#d4e3ef"/>'
        s += line(cx, mid - h / 2, cx, mid + h / 2, slate, 2)
        s += line(cx - 162, mid, cx + 159, mid, "#91aaa9", 1.9, "7 7")
        for dx, name, color in ((-w / 4, "PTFE", teal), (w / 4, "HiK", ink)):
            s += txt(cx + dx, mid - 30, name, 19, color, "middle", 700)
            s += txt(cx + dx, mid + 39, name, 19, color)
        s += txt(cx, mid + 135, "Image below dashed line", 16, slate)
        s += (
            line(cx + 114, mid - 9, cx + 114, mid + 9, orange, 8.5)
            + line(cx + 122, mid, cx + 165, mid, orange, 2.1)
            + txt(cx + 169, mid + 6, "Feed", 17, orange, "start", 700)
        )
    else:
        s += f'<rect x="{cx - w / 2}" y="{mid - h / 2}" width="{w}" height="{h / 2}" rx="2" fill="#c3e2dd" stroke="{teal}" stroke-width="2.1"/>'
        s += path(
            [(cx - 114, mid), (cx - 114, top), (cx + 114, top), (cx + 114, mid - 12)],
            ink,
            5.5,
        ) + line(cx - 180, mid, cx + 180, mid, slate, 5.4)
        s += txt(cx, mid - 43, "Dielectric block", 18, teal, "middle", 700) + line(
            cx + 114, mid - 13, cx + 114, mid + 1, orange, 8.5
        )
        s += (
            line(cx + 114, mid + 1, cx + 114, mid + 48, orange, 2.7)
            + line(cx + 104, mid + 1, cx + 104, mid + 48, ink, 2.5)
            + line(cx + 124, mid + 1, cx + 124, mid + 48, ink, 2.5)
        )
        s += txt(cx - 49, mid + 30, "Metal sheet", 18, slate) + txt(
            cx + 114, mid + 72, "Coax feed", 18, orange, "middle", 700
        )
        s += txt(cx - 49, mid + 65, "3.02 in wide", 18, slate) + txt(
            cx - 49, mid + 90, "1.51 in high", 18, slate
        )
    return s


layout += (
    elevation(214, False)
    + elevation(686, True)
    + path([(438, 170), (468, 170)], teal, 3.4)
    + path([(458, 160), (468, 170), (458, 180)], teal, 3.4)
)


# Geometry views are schematic. Arrowheads mark dimensions, dots mark physical connections.
def rect(x, y, w, h, fill, stroke="none", sw=1, rx=0):
    return f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}" rx="{rx}"/>'


def circle(x, y, r, c, stroke="none", sw=1):
    return f'<circle cx="{x}" cy="{y}" r="{r}" fill="{c}" stroke="{stroke}" stroke-width="{sw}"/>'


def poly(seq, color):
    return '<polygon points="' + " ".join(f"{x},{y}" for x, y in seq) + f'" fill="{color}"/>'


def dim(x1, y1, x2, y2, c=slate, k=6.2):
    dx = x2 - x1
    dy = y2 - y1
    length = math.hypot(dx, dy)
    dx *= k / length
    dy *= k / length
    s = line(x1, y1, x2, y2, c, 1.6)
    for x, y, a in ((x1, y1, 1), (x2, y2, -1)):
        s += poly(
            [
                (x, y),
                (x + a * dx - 0.42 * dy, y + a * dy + 0.42 * dx),
                (x + a * dx + 0.42 * dy, y + a * dy - 0.42 * dx),
            ],
            c,
        )
    return s


def label(x, y, t, anchor="middle", color=ink, fs=18, bold=True):
    return txt(x, y, t, fs, color, anchor, 700 if bold else 400)


def lead(points, c=slate):
    return path(points, c, 1.6) + circle(*points[0], 3.1, c)


def cylinder():
    # Screen and jacket are separate conductors. Pin and plate touch.
    s = (
        label(176, 30, "Side view", fs=21)
        + label(643, 30, "Feed detail in cross section", fs=21)
        + line(371, 18, 371, 267)
    )
    s += rect(140, 75, 72, 128, "#d5e3e8", ink, 2.4) + rect(139, 199, 74, 6, teal)
    s += line(140, 68, 140, 44, slate) + line(212, 68, 212, 44, slate) + dim(140, 57, 212, 57)
    s += label(228, 63, "286 mm", "start", ink, 18)
    s += line(130, 75, 67, 75, slate) + dim(78, 75, 78, 221)
    s += label(63, 133, "Top", "end", slate, 17) + label(63, 154, "height", "end", slate, 17)
    s += label(227, 134, "Metal", "start", ink, 18) + label(227, 156, "cylinder", "start", ink, 18)
    s += rect(20, 221, 150, 6, ink) + rect(182, 221, 167, 6, ink)
    s += rect(174, 205, 4, 64, orange) + rect(166, 221, 4, 48, ink) + rect(182, 221, 4, 48, ink)
    s += label(25, 249, "Metal screen", "start", ink, 17) + label(
        206, 265, "Coaxial line", "start", slate, 17
    )
    s += lead([(184, 252), (197, 252), (201, 258)])
    s += f'<rect x="124" y="188" width="104" height="51" rx="5" fill="none" stroke="{orange}" stroke-width="2" stroke-dasharray="6 4"/>'
    s += path([(230, 196), (292, 196), (292, 182), (389, 182)], orange, 1.9, "6 5") + poly(
        [(397, 182), (387, 177), (387, 187)], orange
    )
    # Hollow wall and bottom plate in section.
    s += rect(437, 54, 11, 42, ink) + rect(821, 54, 11, 42, ink)
    s += rect(437, 93, 395, 12, teal)
    s += label(632, 76, "Bottom plate of cylinder", color=teal, fs=19)
    s += rect(400, 171, 212, 10, ink) + rect(657, 171, 233, 10, ink)
    s += rect(604, 174, 8, 84, ink) + rect(657, 174, 8, 84, ink)
    s += rect(628, 105, 13, 153, orange)
    s += line(833, 105, 872, 105, slate) + dim(861, 105, 861, 171, slate, 7)
    s += label(849, 134, "13.9 mm", "end", ink, 18) + label(
        849, 155, "air gap", "end", slate, 17, False
    )
    s += lead([(635, 132), (560, 132), (544, 143)], orange) + label(
        537, 149, "Pin Ø 6.35 mm", "end", orange, 18
    )
    s += label(419, 204, "Metal screen", "start", ink, 18) + lead([(491, 176), (491, 188)])
    s += lead([(661, 218), (710, 218)], ink) + label(721, 224, "Coax shield", "start", ink, 18)
    s += lead([(635, 243), (557, 243)], orange) + label(
        545, 249, "Center conductor", "end", orange, 18
    )
    return svg(
        282,
        s,
        "The coax shield meets the metal screen. The center pin passes through the screen opening and touches the underside of the cylinder. The rest of the bottom plate sits 13.9 mm above the screen.",
        "The pin connects the coax center conductor to the bottom plate. The coax shield connects to the screen. The plate and screen are separated by air. Gap and connector enlarged for clarity.",
        "cylinder",
    )


def liquid_view():
    s = (
        label(232, 30, "Antsolve, 2 mm wall", fs=20)
        + label(690, 30, "NEC-2 / OpenNEC", fs=20)
        + line(460, 16, 460, 200)
    )
    s += rect(38, 120, 394, 16, "#bfcdd4") + rect(38, 136, 394, 58, "#cae8e5")
    s += line(38, 120, 432, 120, "#9fb0bb", 1.4)
    s += line(48, 136, 422, 136, teal, 2)
    s += lead([(109, 128), (75, 102), (50, 102)], slate) + label(
        86, 107, "2 mm wall", "start", slate, 17
    )
    s += label(233, 171, "Liquid half-space", color=teal)
    s += rect(486, 136, 411, 58, "#cae8e5") + line(486, 136, 897, 136, teal, 2)
    s += label(688, 171, "Uniform liquid half-space", color=teal)
    s += label(673, 109, "Air", color=slate, fs=17, bold=False)
    for x in (0, 458):
        s += rect(x + 97, 68, 239, 10, ink, rx=5) + rect(x + 211, 67, 11, 12, orange)
        s += label(x + 217, 57, "Dipole axis", "middle", ink, 17, False)
        s += line(x + 337, 73, x + 379, 73, slate) + dim(x + 368, 73, x + 368, 136)
        s += label(x + 381, 110, "h", "start", slate, 20)
    return svg(
        210,
        s,
        "A horizontal dipole sits the same distance from the liquid in both models. In Antsolve a 2 mm wall touches the liquid. NEC-2 and OpenNEC fill this space with air.",
        "The axis-to-liquid distance h was 15 mm at 835 and 900 MHz and 10 mm at 2450 MHz. Wall detail enlarged.",
        "liquid",
    )


def range_view():
    s = label(475, 31, "Separation  3, 10 or 30 m", "middle", ink, 19)
    s += dim(214, 45, 720, 45, slate, 8)
    s += line(211, 54, 211, 164, light, 1.7, "6 5") + line(722, 54, 722, 164, light, 1.7, "6 5")
    s += rect(35, 194, 851, 8, ink) + label(458, 225, "Conducting plane", color=slate, fs=18)
    s += rect(139, 123, 144, 7, ink, rx=3) + rect(204, 119, 14, 15, orange)
    s += label(211, 102, "Transmitter", fs=18) + label(105, 168, "2 m", "end", slate, 18)
    s += dim(116, 127, 116, 194) + line(113, 127, 136, 127, slate)
    for y in [72, 112, 161]:
        s += line(
            654,
            y,
            790,
            y,
            teal if y == 112 else "#87b8b2",
            6 if y == 112 else 3,
            "" if y == 112 else "6 5",
        )
        s += circle(722, y, 6, teal if y == 112 else "#87b8b2")
    s += label(623, 78, "Receiver", "end", teal, 18) + label(
        623, 101, "height scan", "end", teal, 18
    )
    s += (
        dim(808, 72, 808, 161, teal, 8)
        + label(820, 102, "1–4 m", "start", ink, 17)
        + label(820, 126, "or 2–6 m", "start", ink, 17)
    )
    s += path([(211, 131), (457, 193), (722, 116)], "#93a6b2", 1.9, "7 7")
    s += path([(211, 124), (722, 109)], "#93a6b2", 1.9, "7 7")
    s += label(405, 101, "Direct path", color=slate, fs=16, bold=False) + label(
        450, 164, "Reflected path", color=slate, fs=16, bold=False
    )
    return svg(
        238,
        s,
        "The transmitter stays at two meters. The receiver scans vertically at each of three horizontal distances. The drawing shows horizontal polarization.",
        "Horizontal polarization shown. The receiver scanned 1–4 m at 3 m and 10 m separation, and 2–6 m at 30 m.",
        "range",
    )


def sleeve_view():
    s = label(192, 34, "Bare rod", fs=20) + label(630, 34, "Rod with sleeve", fs=20)
    s += line(416, 15, 416, 224)
    for x in (159, 565):
        s += rect(x - 111, 188, 222, 7, ink) + rect(x - 5, 52, 10, 136, ink)
        s += rect(x - 5, 179, 10, 9, orange)
        s += label(x, 221, "Conducting plane", "middle", slate, 17, False)
    s += dim(117, 52, 117, 188) + line(113, 52, 152, 52, slate)
    s += label(105, 107, "126.2", "end", slate, 18) + label(105, 130, "mm", "end", slate, 17)
    s += lead([(159, 112), (198, 112), (228, 89)]) + label(
        235, 94, "6 mm diameter", "start", ink, 18
    )
    s += lead([(159, 183), (213, 151), (236, 151)], orange) + label(
        244, 157, "Feed", "start", orange, 17
    )
    s += rect(554, 52, 22, 108, "#b4dbd6", teal, 1.8) + rect(560, 52, 10, 108, ink)
    s += dim(513, 52, 513, 160) + line(508, 52, 550, 52, slate) + line(508, 160, 552, 160, slate)
    s += label(499, 99, "100.1", "end", slate, 18) + label(499, 122, "mm", "end", slate, 17)
    s += lead([(573, 99), (623, 78), (660, 78)], teal) + label(
        674, 84, "10 mm outer diameter", "start", teal, 18
    )
    s += label(674, 109, "Relative permittivity 2.1", "start", slate, 17, False)
    s += lead([(565, 172), (617, 155), (658, 155)]) + label(
        672, 161, "26.1 mm exposed", "start", ink, 18
    )
    return svg(
        238,
        s,
        "A sleeve covers the top 100.1 mm of the rod. The lower 26.1 mm remains exposed.",
        "",
    )


def loop_view():
    s = label(215, 31, "Square loop", fs=21) + label(696, 31, "Coated wire cross section", fs=21)
    s += line(422, 24, 422, 232)
    s += rect(116, 61, 153, 153, "none", "#8acac1", 18, rx=11) + rect(
        116, 61, 153, 153, "none", ink, 4, rx=11
    )
    s += (
        rect(258, 130, 22, 14, orange)
        + line(276, 137, 314, 137, orange, 2.3)
        + label(323, 143, "Feed", "start", orange, 18)
    )
    s += label(192, 127, "203.2 mm", fs=18) + label(192, 151, "perimeter", fs=18, bold=False)
    s += circle(592, 142, 78, "#bee2dc", teal, 2) + circle(592, 142, 13.36, ink)
    s += (
        lead([(594, 140), (665, 103), (711, 103)])
        + label(722, 108, "Metal radius", "start", ink, 18)
        + label(722, 130, "0.3175 mm", "start", slate, 17, False)
    )
    s += (
        lead([(644, 184), (687, 184), (713, 184)], teal)
        + label(722, 189, "Outer radius", "start", teal, 18)
        + label(722, 211, "1.8542 mm", "start", slate, 17, False)
    )
    return svg(
        241,
        s,
        "The square loop has its source centered on the right side. A concentric jacket surrounds the wire.",
        "The feed is assumed to be at mid-side. The wire is enlarged at left. The cross section at right is to scale.",
    )


def radial_view():
    s = label(216, 31, "Side view", fs=21) + label(682, 31, "Plan view", fs=21)
    s += line(463, 17, 463, 218)
    s += line(199, 51, 199, 153, ink, 5.5) + line(88, 154, 309, 154, teal, 4)
    s += circle(199, 154, 6, orange)
    s += rect(30, 199, 403, 20, "#d5e4e9") + line(30, 199, 433, 199, slate, 2.5)
    s += dim(82, 154, 82, 199, slate) + label(68, 182, "h", "end", slate, 19)
    s += label(222, 83, "33.5 ft vertical", "start", ink, 18) + label(
        225, 140, "33 ft radials", "start", teal, 17
    )
    s += lead([(199, 154), (179, 181), (142, 181)], orange) + label(
        136, 186, "Feed", "end", orange, 17
    )
    s += label(399, 189, "Soil", "end", slate, 17, False)
    s += line(585, 128, 765, 128, teal, 5.4) + line(675, 48, 675, 208, teal, 5.4)
    s += circle(675, 128, 7, orange)
    s += lead([(675, 128), (729, 87), (774, 87)], orange) + label(
        781, 93, "Hub", "start", orange, 18
    )
    s += label(638, 109, "90°", fs=17)
    s += '<path d="M643 128 A32 32 0 0 1 675 96" stroke="#92a6ae" stroke-width="1.7" fill="none"/>'
    s += label(724, 168, "Four radial", "start", teal, 17) + label(
        724, 190, "wires", "start", teal, 17
    )
    return svg(
        235,
        s,
        "The hub and all four orthogonal radial wires are raised together. A 33.5 foot vertical extends above the feed.",
        "The height h refers to the hub and all four radials. The length of the vertical stayed fixed.",
    )


def diameter_view():
    s = dot(61, 28, 6.6) + label(76, 34, "Measured", "start", ink, 19)
    for x, name, color, dash in [
        (220, "NEC-2 / OpenNEC", orange, "9 6"),
        (473, "Antsolve gap", teal, ""),
        (686, "Coax + disk", violet, "3 6"),
    ]:
        s += line(x, 28, x + 43, 28, color, 4.2, dash)
        s += label(x + 54, 34, name, "start", ink, 19)
    s += label(60, 72, "Height above screen, m", "start", ink, 19)
    curves = [
        [
            (d * mmdeg, val(row, key) * mmdeg / 1000)
            for d, row in zip(diameters, dscan, strict=True)
            if val(row, key) is not None
        ]
        for key in ("measured", "nec2", "default")
    ]
    curves.append([(d * mmdeg, height_models["disk"][d] * mmdeg / 1000) for d in diameters])
    s += chart(
        63,
        864,
        92,
        243,
        (0, 127),
        (1.36, 2.4),
        [0, 25, 50, 75, 100, 125],
        [1.4, 1.6, 1.8, 2, 2.2, 2.4],
        curves,
        r=6.3,
    )
    s += label(462, 302, "Cylinder diameter, mm", color=slate, fs=18, bold=False)
    return svg(
        320,
        s,
        "The measured height decreases as diameter increases. Neither wire scan bracketed the last crossing.",
        "At 6.9 mm, shifting the disk model’s coax reference to match the measured high-resistance zero would require 1,377 Ω. The resistance in figure 2 peaks near 980 Ω.",
        "dia",
    )


def bonded_view():
    s = legend(30)
    for label, part, x in [
        ("Conductance, mS", "re", 64),
        ("Susceptance, mS", "im", 521),
    ]:
        series = [
            [(int(r["case"].split()[1]), float(r[k + "_" + part])) for r in box[:8]]
            for k in ["measured", "nec2", "default"]
        ]
        assert all(abs(val(r, "nec2") - val(r, "opennec")) < 0.1 for r in box[:8])
        ss = [v for a in series for _, v in a]
        step = 10 if (max(ss) - min(ss)) < 46 else 20
        grid = list(
            range(
                int(math.floor(min(ss) / step)) * step,
                int(math.ceil(max(ss) / step) + 1) * step,
                step,
            )
        )
        s += txt(x, 63, label, 20, ink, "start", 700)
        s += chart(
            x,
            x + 358,
            82,
            220,
            (1050, 1350),
            (grid[0], grid[-1]),
            [1060, 1140, 1200, 1280, 1340],
            grid,
            series,
            r=6,
        )
        s += txt(x + 177, 274, "Frequency, MHz", 18, ink)
    return svg(
        289,
        s,
        "Centered rod. Dots are measured conductance and susceptance. Curves join the predicted values at the same eight frequencies.",
        "Center position. OpenNEC overlaps NEC-2 at this scale. "
        + internal("Page 23 gives both positions.", 23),
        "box",
    )
