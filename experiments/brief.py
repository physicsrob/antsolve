"""Compose the optional research brief from the fixed December study and SVG figures.

Run with system Python with ReportLab 4 and DejaVu fonts. The narrative and
the quoted timings refer to the archived baseline, not a future replay.
"""

import os
import re
from datetime import datetime, timezone
from pathlib import Path
from xml.etree import ElementTree

from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

ROOT = Path(__file__).resolve().parents[1]
D = ROOT / "research"
W, H = 612, 792
INK = "#112E39"
TEAL = "#006C67"
MUTED = "#45616D"
RUST = "#A64420"
PALE = "#E6F2EF"
RULE = "#C5D6D9"
NAVY = "#153947"
PAPER = "#F7FAFA"
LEFT = 44
RIGHT = W - LEFT
SPAN = RIGHT - LEFT
REG = "Book"
BOLD = "Heavy"
MONO = "Code"


def wrap(s, font, size, width):
    row = ""
    for word in s.split():
        test = (row + " " + word).strip()
        if pdfmetrics.stringWidth(test, font, size) > width:
            if not row:
                raise ValueError(f"Long word {word}")
            yield row
            row = word
        else:
            row = test
    if row:
        yield row


class Book:
    def __init__(self):
        folder = Path("/usr/share/fonts/truetype/dejavu")
        for name, file in [
            (REG, "DejaVuSans"),
            (BOLD, "DejaVuSans-Bold"),
            (MONO, "DejaVuSansMono"),
        ]:
            pdfmetrics.registerFont(TTFont(name, str(folder / (file + ".ttf"))))
        self.c = c = Canvas(str(D / "brief.pdf"), pagesize=(W, H), invariant=1, pageCompression=1)
        c.setTitle("Antsolve   |   Can a modern solver reproduce NEC-2?")
        c.setAuthor("Antsolve research")
        c.setSubject(
            "Compatibility, numerical evidence and design of an antenna simulation backend"
        )
        self.n = 0

    def txt(self, x, y, s, size=10.5, font=REG, color=INK, align="start"):
        c = self.c
        c.setFont(font, size)
        c.setFillColor(HexColor(color))
        width = pdfmetrics.stringWidth(s, font, size)
        x -= {"start": 0, "middle": width / 2, "end": width}[align]
        if x < -1 or x + width > W + 1:
            raise ValueError(f"Overflow on {self.n}  {s}")
        c.drawString(x, H - y, s)
        return width

    def box(self, x, y, w, h, col):
        self.c.setFillColor(HexColor(col))
        self.c.rect(x, H - y - h, w, h, fill=1, stroke=0)

    def start(self, title, topic):
        self.n += 1
        self.c.bookmarkPage(f"p{self.n}")
        self.c.addOutlineEntry(topic, f"p{self.n}")
        self.box(0, 0, W, 6, TEAL)
        self.txt(LEFT, 35, "ANTSOLVE", 10, BOLD, TEAL)
        self.txt(114, 35, "/   ANTENNA SIMULATION BACKEND", 8.4, REG, MUTED)
        self.txt(RIGHT, 35, "RESEARCH BRIEF    •    DEC 2026", 8.2, BOLD, MUTED, "end")
        self.box(LEFT, 48, SPAN, 0.7, RULE)
        self.txt(LEFT, 71, f"{self.n:02}    {topic.upper()}", 9, BOLD, RUST)
        size = 24
        while pdfmetrics.stringWidth(title, BOLD, size) > SPAN:
            size -= 0.25
        self.txt(LEFT, 104, title, size, BOLD)
        self.box(LEFT, 751, SPAN, 0.8, RULE)
        self.txt(
            LEFT,
            769,
            "Antsolve   /   Evidence from public and generic wire antennas",
            8.0,
            REG,
            MUTED,
        )
        self.txt(RIGHT, 769, f"{self.n}    /    8", 8.5, BOLD, TEAL, "end")
        self.y = 119

    def end(self):
        if self.y > 746:
            raise ValueError(f"Page {self.n} ran to {self.y}")
        print(f"Page {self.n} ends at {self.y:.1f}")
        self.c.showPage()

    def para(self, s, size=10.35, color=INK, font=REG, space=10):
        line = size * 1.43
        for row in wrap(s, font, size, SPAN):
            self.txt(LEFT, self.y + size, row, size, font, color)
            self.y += line
        self.y += space

    def head(self, s):
        self.txt(LEFT, self.y + 12, s, 12.5, BOLD, TEAL)
        self.y += 20

    def link(self, s, url):
        y = self.y + 8.6
        w = self.txt(LEFT, y, s, 8.6, REG, TEAL)
        self.box(LEFT, y + 2, w, 0.35, TEAL)
        self.c.linkURL(url, (LEFT, H - y - 4, LEFT + w, H - y + 10), relative=0, thickness=0)
        self.y += 16

    def note(self, s):
        size = 10.3
        lines = list(wrap(s, BOLD, size, SPAN - 28))
        h = 23 + 14 * len(lines)
        self.box(LEFT, self.y, SPAN, h, PALE)
        self.box(LEFT, self.y, 3, h, TEAL)
        for i, line in enumerate(lines):
            self.txt(LEFT + 14, self.y + 20 + i * 14, line, size, BOLD, INK)
        self.y += h + 12

    def table(self, head, widths, rows):
        assert sum(widths) == SPAN
        for i, row in enumerate([head, *rows]):
            if i == 0 or i % 2:
                self.box(LEFT, self.y, SPAN, 22, NAVY if not i else PAPER)
            x = LEFT
            for j, (span, text) in enumerate(zip(widths, row, strict=True)):
                color = "#ffffff" if not i else INK
                font = BOLD if i == 0 else REG
                w = self.txt(
                    x + 8 if not j else x + span - 8,
                    self.y + 14.5,
                    text,
                    9.0,
                    font,
                    color,
                    "start" if not j else "end",
                )
                if w > span - 12:
                    raise ValueError(f"Table width {span} too small for {text}")
                x += span
            self.y += 22
        self.box(LEFT, self.y, SPAN, 0.6, RULE)
        self.y += 13

    def figure(self, name):
        # Draw the limited vector vocabulary emitted by experiments.figures.
        root = ElementTree.parse(D / "figures" / (name + ".svg")).getroot()
        scale = (SPAN + 28) / 900

        def x(v):
            return LEFT - 14 + float(v) * scale

        def y(v):
            return self.y + float(v) * scale

        def d(v):
            return float(v) * scale

        for element in root.iter():
            typ = element.tag.split("}")[-1]
            a = element.attrib
            c = self.c
            if typ in ("svg", "title", "desc", "g"):
                continue
            if typ == "text":
                self.txt(
                    x(a["x"]),
                    y(a["y"]),
                    element.text,
                    d(a["font-size"]),
                    BOLD if a["font-weight"] == "700" else REG,
                    a["fill"],
                    a["text-anchor"],
                )
            elif typ == "rect":
                if a["width"] != "100%":
                    self.box(x(a["x"]), y(a["y"]), d(a["width"]), d(a["height"]), a["fill"])
            elif typ == "circle":
                c.setFillColor(HexColor(a["fill"]))
                c.setStrokeColor(HexColor("#ffffff"))
                c.setLineWidth(d(a["stroke-width"]))
                c.circle(x(a["cx"]), H - y(a["cy"]), d(a["r"]), fill=1, stroke=1)
            elif typ in ("path", "polyline"):
                c.saveState()
                c.setStrokeColor(HexColor(a["stroke"]))
                c.setLineWidth(d(a["stroke-width"]))
                if "stroke-dasharray" in a:
                    c.setDash([d(v) for v in a["stroke-dasharray"].split()])
                coords = re.findall(r"[-+]?\d*\.?\d+(?:e[-+]?\d+)?", a.get("d", a.get("points")))
                p = c.beginPath()
                for i, (u, v) in enumerate(zip(coords[::2], coords[1::2], strict=True)):
                    (p.lineTo if i else p.moveTo)(x(u), H - y(v))
                c.drawPath(p)
                c.restoreState()
            else:
                raise ValueError(typ)
        self.y += d(root.attrib["height"]) + 6


def overview(b):
    b.start("Can a modern solver reproduce NEC-2?", "Decision")
    b.para(
        "Yes, for a useful subset of wire antennas. Test whether an existing engine can supply the compatibility layer and reusable operations.",
        12.5,
    )
    b.note(
        "Use one PyTorch solver with reusable responses. Accelerate matrix assembly with a registered CPU operator. Keep the NEC interpreter and report writer separate. Qualify one named dialect first."
    )
    b.head("Start with a dipole anyone can reproduce")
    b.para(
        "The 64 core problems include four NEC manual reconstructions, 20 variants from W4RNL and 40 generic antennas. Every case has port checks in both formats."
    )
    b.table(
        ["Free-field case", "MHz", "R, Ω", "X, Ω", "Peak, dBi"],
        [217, 92, 65, 75, 75],
        [
            ["Half-wave dipole in free space", "299.792458", "84.82", "48.02", "2.18"],
            ["Inverted V over a perfect plane", "3.8", "13.57", "−229.26", "7.59"],
            ["Horizontal wire, perfect plane", "7.15", "18.73", "−12.74", "8.83"],
            ["Same wire, simple reflection", "7.15", "41.96", "−12.72", "4.98"],
            ["Same wire, Sommerfeld–Norton", "7.15", "49.77", "−15.48", "4.22"],
        ],
    )
    b.para(
        "PyNEC 2.4.1. The first wire is 0.5 m long with a 1 mm radius and 21 segments. The last three use a 20 m wire 4 m high with 41 segments. The peak is sampled on a 3° × 6° grid.",
        9.15,
        MUTED,
    )
    b.head("What passed")
    b.para(
        "NumPy and CPU PyTorch each met the matrix, current, impedance and gain thresholds on all 59 eligible cases. The remaining five use Sommerfeld–Norton ground. See page 5. A further 192 variations across 12 families passed the same tests with both NumPy and PyTorch using selective acceleration."
    )
    b.para(
        "PyNEC was the one live reference. The tensor solver shares its conventions. Published numerical examples and measured Yagi data provide separate checks. Variants within a family are correlated."
    )
    b.head("What to share")
    b.para(
        "The core archive adds a two-execution job, six circuits and a seven-height sweep. The NBS supplement reconstructs an antenna-range experiment. The 92 jobs in two formats use only published or generic geometry.",
        10.15,
    )
    b.link(
        "Numerical Electromagnetics Code, Part III  /  User’s Guide",
        "https://nec2.org/part_3/toc.html",
    )
    b.link(
        "L. B. Cebik, W4RNL  /  Appreciating EK",
        "https://antenna2.github.io/cebik/content/amod/amod81.html",
    )
    b.end()


def text_and_math(b):
    b.start("One job can ask for two solutions", "Compatibility")
    b.para(
        "In User’s Guide example 1 the antenna is a seven-segment dipole. A voltage source drives absolute segment 4. XQ requests the first solution. A load, a charge request and a near-field request follow. The original source remains active.",
        11.1,
    )
    b.table(
        ["Trigger", "Published impedance", "Prototype", "New observations"],
        [89, 153, 143, 139],
        [
            ["XQ", "82.698 + j46.306", "82.701 + j46.320", "Unloaded current"],
            ["NE", "92.698 + j41.941", "92.701 + j41.955", "Charge and field"],
        ],
    )
    b.para(
        "Impedance in ohms at 299.8 MHz. The two input styles each reproduced 13 published quantities within 0.018% using the historical job sequence. This trace has its own limited interpreter.",
        9.2,
        MUTED,
    )
    b.head("The parser can change the antenna")
    b.para(
        "GNU Fortran read all 856 fixed records correctly. The C++ reader recovered all 423 free-field geometry records. Given the fixed versions, it silently changed 86 and rejected 102. Specify the dialect. An E10.3 field reads “3” as 0.003 and “3.” as three."
    )
    b.para(
        "Two collinear 0.25 m arms with 25 mm segments and a 20 μm gap gave 78.19 + j44.50 Ω. After a rigid 45° rotation the same model gave 35.44 − j7,304.65 Ω. The reference had disconnected the arms. The rule tests the sum of absolute coordinate differences against 0.1% of each adjacent segment length. It predicted all 204 outcomes in this two-arm test."
    )
    b.head("The last printed digit is a separate test")
    b.para(
        "For 59 core and seven NBS examples, an alternate writer used the NumPy results to match the measured C++ row widths. The counts exclude headings, line terminators and pagination."
    )
    b.table(
        ["C++ table", "Exact row strings", "Numerical check"],
        [146, 150, 228],
        [
            ["Antenna inputs", "68 / 68", "All fields agree"],
            ["Segment currents", "3,981 / 4,066", "All rows agree as numbers"],
            ["Radiation pattern", "175,000 / 225,360", "One total gain differs, near −184 dBi"],
        ],
    )
    b.para(
        "Two loop tilts near ±84.375° straddled a rounding boundary. A separate formatting test shared the same unrounded data with GNU Fortran. With leading zeros on wire coordinates and lengths, all 458,988 tested rows matched byte for byte across 132 reports. External readers remain untested.",
        10.1,
    )
    b.link("NEC example 1  /  Published output", "https://nec2.org/part_3/examples/ex1.out")
    b.link(
        "NEC-81 in Python  /  Reported differences from Fortran",
        "https://udel.edu/~mm/nec81/fidelity.html",
    )
    b.end()


def workloads(b):
    b.start("The requested output changes the winner", "Workloads")
    b.para(
        "Run each of the 59 supported core antennas twice. First request the feed impedance, power and all currents. Then add both complex field components, total gain and a sampled gain integral. The median model has just 31 segments.",
        11.1,
    )
    b.note(
        "Through currents, PyNEC was faster on 55 of 59 cases. With full patterns, PyTorch was faster on 55 of 59. That comparison uses up to four PyTorch threads and the optional CPU operator where eligible."
    )
    b.head("Time per antenna, in milliseconds")
    b.table(
        ["Case", "PyNEC", "Torch", "PyNEC + fields", "Torch + fields"],
        [164, 63, 71, 114, 112],
        [
            ["Loaded manual dipole", "0.12", "0.74", "8.63", "1.99"],
            ["Half-wave dipole", "0.26", "0.72", "10.51", "3.34"],
            ["Phased pair", "0.68", "0.86", "14.08", "7.87"],
            ["Three-element Yagi", "1.35", "1.17", "17.33", "10.90"],
            ["Inverted V", "0.69", "5.73", "9.29", "10.47"],
            ["Wire, simple reflection", "1.00", "6.72", "10.61", "12.94"],
            ["Reflector, free space", "509.61", "66.32", "650.68", "129.91"],
        ],
    )
    b.para(
        "Warm libraries, fresh geometry and results copied into host arrays. PyNEC uses one thread. Torch uses four here. Free space has 3,660 directions and ground has 1,860. Both columns with fields include the solve. No deck parsing or text output is timed.",
        9.15,
        MUTED,
    )
    b.head("Does it still work with one thread?")
    b.para(
        "With a single thread on each side, PyTorch won two jobs through currents and 36 with fields. With four threads, even ordinary tensors without the operator won 49 pattern jobs. The four losses with acceleration enabled were a monopole, an inverted V and the two horizontal wires over ground."
    )
    b.head("A frequency sweep changes the result again")
    b.para(
        "A 51-segment dipole across 201 frequencies took 131 ms on one PyNEC frequency card. Four-thread PyTorch took 247 ms computing every interaction, or 43 ms when it reused equal segment separations. The latter used ordinary tensors. Both recomputed the electrical basis and solved at every frequency."
    )
    b.para(
        "The examples share geometry families. These counts describe this suite, with performance on one CPU. The study kit includes public_speed.csv and frequency.csv with per-case timings and numerical checks.",
        9.15,
        MUTED,
    )
    b.end()


def pytorch(b):
    b.start("One PyTorch model, one fast CPU kernel", "PyTorch")
    b.para(
        "One PyTorch model can solve a dipole, differentiate a matching objective and sweep the feed phases on an array. The only specialized CPU kernel in this experiment evaluates segment interactions.",
        11.3,
    )
    b.head("How does the extension change the result?")
    b.table(
        ["Warm job, ms", "PyNEC", "Torch 1", "Op 1", "Torch 4", "Op 4"],
        [187, 67, 70, 63, 72, 65],
        [
            ["Dipole, 21 segments", "0.27", "3.62", "0.80", "3.66", "0.70"],
            ["Yagi, 63", "1.20", "7.05", "1.48", "6.93", "0.97"],
            ["Regular array, 128", "4.14", "19.34", "3.12", "17.37", "1.69"],
            ["Regular array, 512", "77.62", "292.48", "37.67", "263.18", "11.65"],
            ["Irregular array, 1,024", "397.13", "1,285.50", "167.09", "649.47", "52.05"],
            ["Irregular, 512 with fields", "150.53", "442.49", "165.28", "320.83", "60.21"],
        ],
    )
    b.para(
        "Times through physical currents on an Intel Core Ultra 5 125H. The last row includes 3,660 directions. Torch uses ordinary tensors. Op uses the same solver with a compiled fill. The numbers indicate CPU threads. PyNEC ran with one thread. Medians of three to seven runs exclude import time.",
        9.15,
        MUTED,
    )
    b.note(
        "With four fill workers and one solver thread, PyTorch and the direct C++ and NumPy path took 95 and 94 ms on 1,024 irregular segments. A repeat gave 107 and 98 ms. We would keep one solver and accelerate selected operations."
    )
    b.head("What the operator does")
    b.para(
        "It accepts normalized geometry and sparse basis weights and returns a dense complex matrix. Geometry, loads, solution, ports, circuits and fields remain visible to PyTorch. The operator covers ordinary free-space wires. Ground images and the extended kernel still use ordinary tensors."
    )
    b.head("The cost of a derivative")
    b.para(
        "On 58 checks the largest relative difference from ordinary PyTorch derivatives was 1.71 × 10⁻¹¹. Recomputing interactions during the reverse pass reduced cumulative forward saves from 465 to 2.46 MB on a 256-segment array. These counts include repeated saves. They do not measure peak memory."
    )
    b.para(
        "Forward time fell from 109 to 9.8 ms. Backward time rose from 167 to 284 ms. The combined median went from 274 to 294 ms. Keep the ordinary tensor path available for design work."
    )
    b.link(
        "PyTorch  /  Custom operators",
        "https://docs.pytorch.org/tutorials/advanced/python_custom_ops.html",
    )
    b.end()


def earth(b):
    b.start("Height changes the ground comparison", "Finite ground")
    b.para(
        "Use a 0.5 m wire of 1 mm radius at 299.792458 MHz. Vary the height of its lowest point. The soil has relative permittivity 13 and conductivity 0.005 S/m. A separate plane-wave integration checks the reflected part of the operator. Both calculations use the same wire basis."
    )
    b.figure("ground")
    b.head("Where the approximation breaks down")
    b.para(
        "On the horizontal wire at 5 mm, simple reflection predicted a nonphysical −16.16 Ω feed resistance. PyNEC Sommerfeld–Norton gave +183.32 Ω. Direct integration gave +183.54 Ω. Such low clearances stress the approximation. The two positive numbers still require physical validation."
    )
    b.head("Another frequency exposed a disputed reference")
    b.para(
        "For a published 20 m wire at 7.15 MHz, simple reflection agreed with the reported NEC-81 impedances within 0.067 Ω at seven heights. At 0.02 wavelengths, the local and published Sommerfeld–Norton results differed by 19.69 Ω. The local direct integral was within 0.074 Ω of PyNEC. Retain the discrepancy until the originating build, ground tables and exact inputs can be compared."
    )
    b.link(
        "Mike Markowski  /  40 m horizontal dipole height sweep",
        "https://udel.edu/~mm/nec5/dipoleHgtSweep.html",
    )
    b.link(
        "NEC-2  /  Modeling guidance and ground limitations", "https://nec2.org/part_3/secii.html"
    )
    b.end()


def costs(b):
    b.start("Reuse the part that stays fixed", "CPU performance")
    b.para(
        "For many source phases, solve for each independent drive once and combine the complex current or field columns. Compute accepted power for each combination. Changing frequency or geometry requires new columns."
    )
    b.figure("phases")
    b.head("Two different kinds of reuse")
    b.para(
        "A driver moves in front of 25 passive rods above finite ground. In this PyNEC and SciPy experiment, block elimination keeps the 1,025-segment reflector factored and recomputes both couplings to the 41-segment driver. The first solve through currents took 721 ms."
    )
    b.table(
        ["Measured workload", "PyNEC", "Full LAPACK", "Reuse"],
        [249, 89, 96, 90],
        [
            ["Next position, currents only", "911 ms", "718 ms", "76 ms"],
            ["Next position, plus 1,860 directions", "1,043 ms", "870 ms", "203 ms"],
            ["Five positions from scratch, currents", "4,865 ms", "3,867 ms", "1,087 ms"],
            ["Five positions from scratch, with fields", "5,189 ms", "4,338 ms", "1,699 ms"],
        ],
    )
    b.para(
        "Example 5 changes the termination on a log-periodic array. PyTorch with the CPU operator took 4.24 ms for 101 loads, including 12 terminal responses and 37 field directions. PyNEC took 47.81 ms reusing one context. For one load PyNEC won, 1.92 ms to 3.13 ms. Both used one thread."
    )
    b.link(
        "NEC example 5  /  Array geometry and feed lines",
        "https://www.nec2.org/part_3/examples/ex5.html",
    )
    b.end()


def design(b):
    b.start("A better peak can hide a weaker band", "Design and derivatives")
    b.para(
        "A three-element Yagi was optimized twice in free space. Both runs varied three lengths and two gaps, held the mesh fixed and included mismatch to 50 Ω. The first maximized forward realized gain at the center. The second optimized a smooth approximation to the worst of 11 frequencies."
    )
    b.figure("band")
    b.table(
        ["Realized gain toward +x", "Initial", "One frequency", "11 frequencies"],
        [208, 90, 110, 116],
        [
            ["At center", "6.95 dBi", "9.03 dBi", "5.65 dBi"],
            ["Worst of 101 frequencies", "−4.60 dBi", "−1.68 dBi", "5.27 dBi"],
        ],
    )
    b.para(
        "The band design retained 5.20 dBi at its weakest sampled frequency on a finer mesh. The single-frequency design beat its baseline on 256 paired dimensional perturbations at center but on only 62 of the 101 frequencies. These are simulation results and provide no guarantee between samples."
    )
    b.head("A derivative is local to the numerical branch")
    b.para(
        "An implicit adjoint and automatic differentiation agreed within 4.7 × 10⁻¹³ relative on 87 checks. At a distance cutoff, the derivative of the active branch was −52 Ω/m while a 10 nm centered difference gave +3,866 Ω/m. Use smooth rules for design and recheck the selected antenna with the required compatibility profile."
    )
    b.end()


def validation(b):
    b.start("Check the pattern against measurements", "Physical evidence and next steps")
    b.para(
        "NBS Technical Note 688 reports range measurements of six Yagis relative to a matched folded dipole. The nominal reconstruction uses lossless wires in free space and a folded driver with assumed spacing. NBS used a height of three wavelengths over ground. No parameter was fitted to match the gains.",
        11.1,
    )
    b.table(
        ["Elements", "Boom length", "Measured", "Simulated", "Difference"],
        [109, 104, 100, 104, 107],
        [
            ["3", "0.4 λ", "7.10 dB", "6.77 dB", "−0.33 dB"],
            ["5", "0.8 λ", "9.20 dB", "8.97 dB", "−0.23 dB"],
            ["6", "1.2 λ", "10.20 dB", "10.17 dB", "−0.03 dB"],
            ["12", "2.2 λ", "12.25 dB", "11.96 dB", "−0.29 dB"],
            ["17", "3.2 λ", "13.40 dB", "13.07 dB", "−0.33 dB"],
            ["15", "4.2 λ", "14.20 dB", "13.82 dB", "−0.38 dB"],
        ],
    )
    b.para(
        "The mean absolute difference is 0.27 dB. All six predictions are low. The report estimates 0.5 dB measurement accuracy. Changing the assumed elevation to 8° above the example soil gives a worst difference of 1.22 dB."
    )
    b.note(
        "On the three-element Yagi, the measured H-plane beamwidth was 72°. The reconstructed model gave 88.1°. A close forward gain can hide a different antenna pattern."
    )
    b.head("What would justify a new backend?")
    b.para(
        "1. Run the same decks under pinned Fortran, C and existing modern implementations. Have two independent consumers read the outputs, including ordered multi-solve jobs."
    )
    b.para(
        "2. Compare extending a maintained engine with the PyTorch wire backend. Measure setup, repeated drives, loads, fields, memory and the cost of preserving compatibility."
    )
    b.para(
        "3. Release a narrow wire profile only after unsupported requests fail clearly. Qualify finite ground, patches and circuit interactions separately. Review implementation provenance before distribution."
    )
    b.head("Data behind this comparison")
    b.para(
        "The NBS supplement includes the six arrays, the reference dipole and a table of 17 modeling choices for each array. The nominal feed-arm spacing of 0.025 wavelengths is an assumption.",
        9.5,
        MUTED,
    )
    b.link(
        "P. P. Viezbicke  /  Yagi Antenna Design, NBS Technical Note 688 (1976)",
        "https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote688.pdf",
    )
    b.end()


if __name__ == "__main__":
    os.environ.setdefault(
        "SOURCE_DATE_EPOCH", str(int(datetime(2026, 12, 16, 23, tzinfo=timezone.utc).timestamp()))
    )
    book = Book()
    for page in (overview, text_and_math, workloads, pytorch, earth, costs, design, validation):
        page(book)
    book.c.save()
