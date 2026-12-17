"""Isolated reference-only probes of files, diagnostics and underrepresented cards."""

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import struct
import subprocess

HERE = Path(__file__).resolve().parent
PROFILES = ("nec2dx", "nec2d", "nec81")
GEOMETRY = set("GA GC GE GF GM GP GR GS GW GX GH SP SC SM".split())
DIPOLE = "GW 1 7 0 0 -0.25 0 0 0.25 0.001"
DIRECTOR = "GW 2 7 0.12 0 -0.225 0.12 0 0.225 0.001"
ELEVATED = "GW 1 7 -0.25 0 0.25 0.25 0 0.25 0.001"
EX = "EX 0 1 4 0 1"
RP = "RP 0 3 1 1000 0 0 45 0"
FR = "FR 0 1 0 0 299.8"
SOIL = "GN 2 0 0 0 13 0.005"
SECOND = "GD 0 0 0 0 6 0.001 0.2 0.1"
SOURCE = [DIPOLE, "GE", EX]
TURNSTILE = [
    "GW 1 7 -0.25 0 -0.01 0.25 0 -0.01 0.001",
    "GW 2 7 0 -0.25 0.01 0 0.25 0.01 0.001",
    "GE",
    EX,
    "EX 0 2 4 0 0 1",
]
GROUND = [ELEVATED, "GE 1", FR]
LOOP = "GA 1 24 0.16 0 360 0.001"
TAPER = DIPOLE.rsplit(" ", 1)[0] + " 0"
GRID = "grid"
NGF = "ngf"


def programs():
    """Card expressions for small, reviewable deck inputs, all with explicit units."""
    yield "dipole", [*SOURCE, RP], None
    yield "explicit_defaults", [*SOURCE, "GN -1", "EK -1", "PQ -1", RP], None
    yield "empty_wire", [DIPOLE, "GW 2 0 0 0 0 0 0 1 0.001", "GE", EX, RP], None
    yield "cancel_network", [*SOURCE, "NT 0 -1", RP], None
    yield "chain", [
        "SP 0 1 0 0 0 0.1 0 0",
        "SC 0 0 0.1 0.1 0",
        "SC 0 3 0.1 0.2 0 0 0.2 0",
        "GE",
    ], None
    for switch in (1, 2):
        yield f"cut{switch}", [ELEVATED, "GE", EX, f"XQ {switch}"], None
    for label, start in (("all", "0"), ("one", "1"), ("pair", "1.002")):
        # Out-of-order tags 1, 3, 2 distinguish tag range from a suffix.
        extra = "GW 3 7 -0.12 0 -0.225 -0.12 0 0.225 0.001"
        yield f"copy_{label}", [
            DIPOLE,
            extra,
            DIRECTOR,
            f"GM 3 1 0 0 0 0 0.5 0 {start}",
            "GE",
        ], None
    yield "loop", [LOOP, "GE", "EX 0 1 1 0 1", RP], None
    yield "arc", ["GA 1 12 0.16 0 180 0.001", "GE", "EX 0 1 6 0 1", RP], None
    yield "helix", ["GH 1 20 0.1 0.2 0.04 0.04 0.04 0.04 0.001", "GE", "EX 0 1 10 0 1", RP], None
    yield "suppress_geometry", ["GP", *SOURCE, RP], None
    yield "taper", [TAPER, "GC 0 0 1.1 0.0005 0.0015", "GE", EX, RP], None
    for mode in range(2, 7):
        screen = "GN 0 8 0 0 13 0.005 0.12 0.001" if mode >= 4 else "GN 0 0 0 0 13 0.005"
        extra = [] if mode == 4 else [SECOND]
        yield f"ground{mode}", [*GROUND, screen, *extra, EX, f"RP {mode} 3 2 1000 0 0 45 90"], None
    yield "no_contact", [ELEVATED, "GE -1", "GN 1", EX, RP], None
    yield "signed_soil", [*GROUND, "GN 0 0 0 0 13 -0.2998", EX, RP], None
    yield "normal_soil", [*GROUND, "GN 0 0 0 0 13 0.005", EX, RP], None
    yield "surface_wave", [*GROUND, "GN 0 0 0 0 13 0.005", EX, "RP 1 2 1 0 1 0 2 0 1000"], None
    yield "cliff_inline", [
        *GROUND,
        "GN 0 0 0 0 13 0.005 6 0.001 0.2 0.1",
        EX,
        "RP 2 3 2 1000 0 0 45 90",
    ], None
    for kind in (1, 2, 3):
        yield f"load{kind}", [*SOURCE, f"LD {kind} 1 4 4 10 0.00000001 1.E-11", RP], None
    for kind in (2, 3):
        wave = f"EX {kind} 1 1 0 45 0 15 0 0 0.5"
        yield f"ellipse{kind}", [DIPOLE, "GE", wave, RP], None
    yield "element", [DIPOLE, "GE", "EX 4 0 0 0 1 0 0 90 0 1", RP], None
    for kind in (1, 2, 3, 8, 9):
        yield f"receive{kind}", [
            DIPOLE,
            "GE",
            "EX 1 3 1 0 30 0 0 15",
            f"PT {kind} 1 4 4",
            "XQ",
        ], None
    yield "near_blank", [*SOURCE, "NE"], None
    yield "near_one", [*SOURCE, "NE 0 1 1 1 0.1"], None
    for kind in ("NE", "NH"):
        yield kind.lower() + "_sphere", [*SOURCE, kind + " 1 2 2 2 0.3 15 45 0.1 10 15"], None
    for kind in range(1, 6):
        suffix = " 0 7" if kind == 5 else ""
        yield f"normalize{kind}", [*TURNSTILE, f"RP 0 3 2 {kind}00 15 0 30 90" + suffix], None
    yield "average_only", [*SOURCE, "RP 0 3 2 2 0 0 45 90"], None
    yield "directive", [*SOURCE, "LD 0 1 4 4 10", "RP 0 3 2 10 0 0 45 90"], None
    yield "plot_gain", [*SOURCE, "PL 3 1 0 3", RP], None
    yield "plot_existing", [*SOURCE, "PL 3 1 0 3", RP], None
    yield "plot_all", [*SOURCE, "PL 3 1 0 4", RP], None
    yield "plot_phi", [*SOURCE, "PL 3 2 0 4", RP], None
    yield "plot_wave", [
        *GROUND,
        "GN 0 0 0 0 13 0.005",
        EX,
        "PL 3 3 3",
        "RP 1 2 1 0 1 0 2 0 1000",
    ], None
    yield "plot_complex", [*SOURCE, "PL 1 1", "XQ"], None
    for switch in (4, 5):
        yield f"plot_sweep{switch}", [
            DIPOLE,
            "GE",
            "FR 0 3 0 0 290 10",
            "EX 0 1 4 1 1 0 50",
            f"PL {switch}",
            "XQ",
        ], None
    yield "plot_current", [*SOURCE, "PL 1 2", "XQ"], None
    yield "plot_near", [*SOURCE, "PL 2 2 4 1", "NE 0 2 1 1 0.1 0 0 0.1"], None
    yield "plot_peak", [*SOURCE, "PL 2 2 5 1", "NE 0 2 1 1 0.1 0 0 0.1"], None
    for switch in (1, 2):
        yield f"geometry{switch}", [DIPOLE, f"GE 0 {switch}", EX, RP], None
    yield "write", [DIPOLE, "GE", FR, "WG"], None
    yield "write_existing", [DIPOLE, DIRECTOR, "GE", FR, "WG"], NGF
    yield "read", ["GF 1", "GE", EX, RP], NGF
    yield "extended", ["GF", DIRECTOR, "GE", EX, RP], NGF
    yield "direct", [DIPOLE, DIRECTOR, "GE", FR, EX, RP], None
    yield "no_ngf", ["GF", "GE", EX, RP], None
    yield "late_gf", [DIPOLE, "GF", "GE", EX, RP], None
    for name, control in (("fr", FR), ("gn", "GN 1"), ("wg", "WG"), ("ld", "LD 4 1 4 4 5 0")):
        yield f"frozen_{name}", ["GF", DIRECTOR, "GE", control, EX, RP], NGF
    yield "frozen_absolute", ["GF", DIRECTOR, "GE", "LD 4 0 4 4 5 0", EX, RP], NGF
    yield "soil", [*GROUND, SOIL, EX, RP], GRID
    yield "no_grid", [*GROUND, SOIL, EX, RP], None
    yield "grid_inside", [*GROUND, "GN 2 0 0 0 13.013 0.005", EX, RP], GRID
    yield "grid_outside", [*GROUND, "GN 2 0 0 0 13.0131 0.005", EX, RP], GRID
    yield "wrong_grid", [*GROUND, "GN 2 0 0 0 8 0.005", EX, RP], GRID
    yield "bad_screen", [*GROUND, "GN 2 8 0 0 13 0.005 0.12 0.001", EX, RP], GRID
    yield "no_en", [*SOURCE, RP], None
    yield "no_action", [DIPOLE, "GE"], None
    yield "existing_listing", [*SOURCE, RP], None
    yield "no_ce", [*SOURCE, RP], None
    yield "unknown_control", [*SOURCE, "ZZ", RP], None
    yield "unknown_geometry", ["ZZ", *SOURCE, RP], None
    yield "missing_gc", [TAPER, "GE", EX, RP], None
    yield "bad_arc", ["GA 1 24 0.16 0 420 0.001", "GE", EX, RP], None
    yield "bad_type", [*SOURCE, "LD 8 1 4 4 10", RP], None
    yield "missing_tag", [DIPOLE, "GE", "EX 0 9 4 0 1", RP], None
    yield "zero_ordinal", [DIPOLE, "GE", "EX 0 1 0 0 1", RP], None
    yield "negative_radius", [DIPOLE.replace("0.001", "-0.001"), "GE"], None
    yield "off_plane", ["SP 0 3 0 0 0 0.1 0 0", "SC 0 0 0.1 0.1 0 0 0.1 0.05", "GE"], None
    yield "missing_sc", ["SP 0 1 0 0 0 0.1 0 0", "GE"], None
    yield "below_ground", [DIPOLE, "GE 1"], None
    yield "in_ground", ["GW 1 7 -0.25 0 0 0.25 0 0 0.001", "GE 1"], None
    yield "mirror_wire", [DIPOLE, "GX 1 100", "GE"], None
    yield "mirror_patch", ["SP 0 0 0 0 0 90 0 0.01", "GX 1 100", "GE"], None
    yield "coupling_limit", [DIPOLE, "GE", "CP 1 1 1 2", "CP 1 3 1 4", "CP 1 5 1 6"], None
    yield "bad_range", [*SOURCE, "LD 0 1 5 4 10", RP], None
    yield "overlap", [*SOURCE, "LD 0 1 4 4 10", "LD 4 1 4 4 5", RP], None
    yield "sum", [*SOURCE, "LD 4 1 4 4 15", RP], None


def record(line, fixed):
    """Serialize only these literal probe expressions without numeric rounding."""
    card, *tokens = line.split()
    n = 2 if card in GEOMETRY else 4
    integers = tokens[:n]
    reals = [v if "." in v else v + "." for v in tokens[n:]]
    if len(tokens) > (9 if n == 2 else 10) or any(len(v) > 19 for v in tokens):
        raise ValueError(line)
    if fixed:
        widths = [4, 5] if n == 2 else [3, 5, 5, 5]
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


def deck(name, lines, profile):
    records = [] if name == "no_ce" else ["CE Contract probe"]
    records.extend(record(line, profile == "nec81") for line in lines)
    if name != "no_en":
        records.append("EN")
    return ("\n".join(records) + "\n").encode("ascii")


def sha(data):
    return hashlib.sha256(data).hexdigest()


def lengths(data):
    """Walk positive, short sequential GNU records from this pinned local build."""
    sizes = []
    i = 0
    while i < len(data):
        if i + 8 > len(data):
            raise ValueError("short record")
        size = struct.unpack_from("<i", data, i)[0]
        end = i + 8 + size
        if size <= 0 or end > len(data) or data[i : i + 4] != data[end - 4 : end]:
            raise ValueError("bad record length")
        sizes.append(size)
        i = end
    return sizes


def invoke(build, binary, data, dest):
    from compatibility.fortran.driver import invoke as run

    try:
        run(build / binary, data, dest)
    except subprocess.CalledProcessError as exc:
        return exc.returncode
    return 0


def grids(build, out):
    from compatibility.fortran.driver import FIXED, FREE, Ground, verify_grid

    soil = Ground(13.0, 0.005, 299.8)
    for profile in (FREE, FIXED):
        for flag in (0, 1):
            name = profile.generator
            dest = out / name / str(flag)
            dest.mkdir(parents=True)
            stdin = soil.stdin(profile)
            if flag:
                stdin = (
                    stdin.replace(b" 0\n", b" 1\n")
                    if profile == FREE
                    else stdin.replace(b"\n0\n", b"\n1\n")
                )
            if invoke(build, name, stdin, dest):
                raise RuntimeError(f"generator failed in {dest}")
            data = (dest / profile.table).read_bytes()
            verify_grid(data, profile, soil)
            dump = dest / ("SOM2D.OUT" if profile == FREE else "somnec.stdout")
            printed = dump.read_bytes() if dump.exists() else b""
            yield dict(
                generator=name,
                flag=flag,
                stdin_sha256=sha(stdin),
                file=profile.table,
                bytes=len(data),
                payload=lengths(data)[0],
                binary_sha256=sha(data),
                flags=flags((dest / (name + ".stderr")).read_text()),
                print_destination=dump.name if flag else "-",
                grid_titles=printed.count(b"GROUND INTERPOLATION GRID"),
            )


def measurements(build, out):
    from compatibility.fortran.driver import FIXED, FREE, INPUT

    for profile in PROFILES:
        grid = FIXED if profile == "nec81" else FREE
        ngf = "fort.20" if profile == "nec81" else "NGF2D.NEC"
        for name, lines, dependency in programs():
            dest = out / profile / name
            dest.mkdir(parents=True)
            data = deck(name, lines, profile)
            (dest / "case.nec").write_bytes(data)
            if dependency == NGF:
                source = out / profile / "write" / ngf
            if dependency == GRID:
                source = out / grid.generator / "0" / grid.table
            if dependency:
                (dest / source.name).write_bytes(source.read_bytes())
            if name == "plot_existing":
                plot = "PLTDAT.NEC" if profile == "nec2dx" else "fort.8"
                (dest / plot).write_bytes(b"-1 -1\n")
            if name == "existing_listing":
                (dest / "case.out").write_bytes(b"initial contents\n")
            status = invoke(build, profile, INPUT, dest)
            row = summarize(dest, name, profile, data, status, dependency)
            if name == "plot_existing":
                if (dest / plot).read_bytes() == b"-1 -1\n":
                    row["role"] = "fallback" if row["file"] != plot else "retained"
                else:
                    row["role"] = "replaced"
            elif dependency:
                changed = (dest / source.name).read_bytes() != source.read_bytes()
                if name == "write_existing":
                    row["role"] = "replaced" if changed else "retained"
                elif changed:
                    raise ValueError(f"input side file changed in {dest}")
            yield row


# Literal identifiers for these reports only. Historical numbers are our map,
# not numbers printed by a solver. Preserve the original channel on each match.
DIAGNOSTICS = {
    "1": "GROUP OF EQUAL TAGS MUST NOT BE ZERO",
    "3": "DATA FAULT ON LOADING CARD",
    "5": "ARC ANGLE EXCEEDS",
    "7": "CARD IS NOT ALLOWED WITH N.G.F.",
    "8": "CORNERS OF QUADRILATERAL PATCH",
    "10": "GF MUST BE FIRST",
    "11": "ERROR IN GROUND PARAMETERS",
    "15": "LOADING MAY NOT BE ADDED",
    "16": "CANNOT WRITE NEW N.G.F.",
    "18": "FAULTY DATA CARD LABEL",
    "19": "GEOMETRY DATA CARD ERROR",
    "20": "GEOMETRY DATA ERROR--PATCH",
    "21": "EXTENDS BELOW GROUND",
    "22": "LIES IN GROUND PLANE",
    "23": "LIES IN PLANE OF SYMMETRY",
    "24": "IMPROPER LOAD TYPE",
    "25": "INCORRECT LABEL FOR A COMMENT",
    "26": "LOADING DATA CARD ERROR, NO SEGMENT HAS AN ITAG",
    "27": "NO SEGMENT HAS AN ITAG OF",
    "28": "TWICE - IMPEDANCES ADDED",
    "32": "NUMBER OF SEGMENTS IN COUPLING CALCULATION",
    "34": "PATCH DATA ERROR",
    "36": "RADIAL WIRE G. S. APPROXIMATION MAY NOT BE USED",
    "40": "SEGMENT DATA ERROR",
    "grid-open": "ERROR OPENING SOMMERFELD GROUND FILE",
    "file-open": "Fortran runtime error: Cannot open file",
    "eof": "Fortran runtime error: End of file",
}
HEADINGS = {
    "geometry": "SEGMENTATION DATA",
    "patch": "SURFACE PATCH DATA",
    "sommerfeld": "SOMMERFELD SOLUTION",
    "matrix": "MATRIX TIMING",
    "ngf": "NUMERICAL GREEN'S FUNCTION",
    "ends": "COORDINATES OF SEGMENT ENDS",
    "feed": "ANTENNA INPUT PARAMETERS",
    "current": "CURRENTS AND LOCATION",
    "budget": "POWER BUDGET",
    "receive": "RECEIVING PATTERN PARAMETERS",
    "normalized": "NORMALIZED RECEIVING PATTERN",
    "electric": "NEAR ELECTRIC FIELDS",
    "magnetic": "NEAR MAGNETIC FIELDS",
    "peak": "PEAK FIELDS",
    "ordinary": "RADIATION PATTERNS",
    "surface": "RADIATED FIELDS NEAR GROUND",
    "gain": "NORMALIZED GAIN",
    "average": "AVERAGE POWER GAIN",
    "directive": "DIRECTIVE GAINS",
    "impedance": "INPUT IMPEDANCE DATA",
    "admittance": "INPUT ADMITTANCE DATA",
    "vswr": "VSWR",
}
ECHO = re.compile(r"(?m)^ \*+ DATA CARD NO\.\s*\d+\s+EN\s")
TRAILER = re.compile(r"(?m)^ RUN TIME =\s*\d+\.\d+\s*\Z")
NONFINITE = re.compile(r"(?i)\b(?:nan|inf(?:inity)?)\b")


def normalized(listing):
    """Replace elapsed digits in timing fields. Preserve units and placement."""
    return re.sub(
        r"(?m)^([ \t]*(?:FILL=|RUN TIME =).*)$",
        lambda m: re.sub(r"\d+\.\d+", "<time>", m[1]),
        listing,
    ).encode("ascii")


def samples(listing):
    """Small ordinary RP grids only. Leave surface waves and normalizations out."""
    from experiments.check_reports import numbers

    inside = False
    for line in listing.splitlines():
        if "RADIATION PATTERNS" in line:
            inside = True
        if "NORMALIZED GAIN" in line or "DATA CARD NO." in line or "AVERAGE POWER GAIN" in line:
            inside = False
        if inside and re.match(r"^\s*[+-]?\d+\.\d+\s", line):
            fields = numbers(line)
            if len(fields) != 11 or not all(map(math.isfinite, fields)):
                raise ValueError(f"unexpected RP row {line!r}")
            yield fields[0], fields[1], fields[4]


def values(data):
    """Count both components of a Fortran complex value."""
    for line in data.decode("ascii").splitlines():
        tokens = re.sub(r"[(),]", " ", line).split()
        row = [float(x.replace("D", "E")) for x in tokens]
        if not row or not all(map(math.isfinite, row)):
            raise ValueError(f"unexpected plot row {line!r}")
        yield row


def side_files(dest, profile, dependency):
    skip = {
        "case.nec",
        "case.out",
        *(profile + "." + ext for ext in ("status", "stdin", "stdout", "stderr")),
    }
    names = sorted(p.name for p in dest.iterdir() if p.name not in skip)
    if not names:
        return {
            "file": "-",
            "role": "-",
            "bytes": "-",
            "layout": "-",
            "file_sha256": "-",
            "extra": "-",
        }
    extra = sorted(set(names) & {"fort.14", "fort.15"})
    if any((dest / p).stat().st_size for p in extra):
        raise ValueError(f"unexpected scratch contents in {dest}")
    if names == ["PLTDAT.NEC", "fort.8"] and (dest / "PLTDAT.NEC").read_bytes() == b"-1 -1\n":
        extra.append("PLTDAT.NEC")
    [filename] = sorted(set(names) - set(extra))
    data = (dest / filename).read_bytes()
    if filename in ("fort.8", "PLTDAT.NEC"):
        lines = list(values(data))
        if lines:
            [width] = {len(line) for line in lines}
            layout = f"{len(lines)}x{width}"
        else:
            layout = "empty"
    else:
        layout = ",".join(map(str, lengths(data))) or "empty"
    return dict(
        file=filename,
        role="input" if dependency else "created",
        bytes=len(data),
        layout=layout,
        file_sha256=sha(data),
        extra=" ".join(extra) or "-",
    )


def flags(stderr):
    return " ".join(re.findall(r"IEEE_[A-Z_]+", stderr)) or "-"


def near_count(listing):
    near = re.search(r"NEAR (?:ELECTRIC|MAGNETIC) FIELDS(.*?)DATA CARD NO", listing, re.S)
    if near is None:
        return "-"
    return len(re.findall(r"(?m)^[ \t]*-?\d+\.\d+[ \t]+-?\d+\.\d+", near[1]))


def summarize(dest, name, profile, data, status, dependency):
    from experiments.check_reports import ports

    listing = (dest / "case.out").read_bytes().decode("ascii")
    channels = {"listing": listing}
    for channel in ("stdout", "stderr"):
        channels[channel] = (dest / (profile + "." + channel)).read_text()
    entries = [
        (number, channel)
        for number, token in DIAGNOSTICS.items()
        for channel, body in channels.items()
        if token in body and not (number == "23" and DIAGNOSTICS["20"] in body)
    ]
    [(diagnostic, channel)] = entries or [("-", "-")]
    echo, trailer = bool(ECHO.search(listing)), bool(TRAILER.search(listing))
    invalid = len(NONFINITE.findall(listing))
    if status:
        outcome = "runtime"
    elif not (echo and trailer):
        outcome = "early"
    else:
        outcome = "nonfinite" if invalid else "complete"
    if outcome in ("runtime", "early") and not entries:
        raise ValueError(f"unrecognized failure in {dest}")
    gains = [g for theta, phi, g in samples(listing)]
    feeds = [f"{tag}/{seg}/{z.real}/{z.imag}" for tag, seg, z in ports(listing)]
    normalizer = re.findall(r"NORMALIZATION FACTOR\s*=\s*(\S+)", listing)
    segments = re.findall(r"TOTAL SEGMENTS USED=\s*(\d+)", listing)
    sections = [key for key, token in HEADINGS.items() if token in listing]
    return dict(
        case=name,
        profile=profile,
        input_sha256=sha(data),
        status=status,
        input_en=int(b"EN" in data.splitlines()),
        echo_en=int(echo),
        trailer=int(trailer),
        nonfinite=invalid,
        outcome=outcome,
        diagnostic=diagnostic,
        channel=channel,
        flags=flags(channels["stderr"]),
        segments=" ".join(segments) or "-",
        sections=" ".join(sections) or "-",
        feeds=" ".join(feeds) or "-",
        normalizer=" ".join(normalizer) or "-",
        near_rows=near_count(listing),
        directions=len(gains),
        total_db=" ".join(map(str, gains)) if 0 < len(gains) <= 6 else "-",
        **side_files(dest, profile, dependency),
        listing_sha256=sha(normalized(listing)),
    )


def plot_rows(replay, raw):
    """Compare the four public PL 3 1 0 3 files with their actual printed tables."""
    from compatibility.models.corpus import table

    variants = [("dx", "nec2dx", "free"), ("free", "nec2d", "free"), ("sun4", "nec81", "sun4")]
    if raw:
        variants = [("dx-raw", "nec2dx", "original"), ("original", "nec2d", "original")]
    for case in table("cases.tsv"):
        if "PL" not in case["cards"].split():
            continue
        name = case["name"]
        nt = 361 if name == "funet-auerbach" else 181
        for folder, profile, key in variants:
            source = replay / folder / name
            digest = sha((source / "case.nec").read_bytes())
            if digest != case[key + "_sha256"] or int((source / (profile + ".status")).read_text()):
                raise ValueError(f"check inputs in {source}")
            report = (source / "case.out").read_bytes().decode("ascii")
            if not (ECHO.search(report) and TRAILER.search(report)) or NONFINITE.search(report):
                raise ValueError(f"check listing in {source}")
            file = "PLTDAT.NEC" if profile == "nec2dx" else "fort.8"
            payload = (source / file).read_bytes()
            rows = list(values(payload))
            if len(rows) != nt * 2:
                raise ValueError(f"unexpected direction count in {source}")
            residuals = []
            for i, ((angle, total), (theta, phi, printed)) in enumerate(
                zip(rows, samples(report), strict=True)
            ):
                if angle != theta or (theta, phi) != (i % nt, 90 * (i // nt)):
                    raise ValueError(f"out of order at sample {i} in {source}")
                residuals.append(abs(total - printed))
            yield dict(
                case=name,
                variant=folder,
                profile=profile,
                input_sha256=digest,
                file=file,
                rows=len(rows),
                plot_sha256=sha(payload),
                max_abs_db=f"{max(residuals):.10g}",
                over_half_digit=sum(x > 0.0050000001 for x in residuals),
            )


def capture(directory, table, items, check):
    records = list(items)
    if not records:
        raise ValueError(f"no records for {table}")
    path = directory / table
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=list(records[0]), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(records)
    print(f"{len(records)} rows in {path}")
    if check and path.read_bytes() != (HERE / table).read_bytes():
        raise ValueError(f"changed results, inspect {path}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path, required=True, help="Fortran harness build directory")
    parser.add_argument(
        "--out", type=Path, required=True, help="new local directory for raw evidence"
    )
    parser.add_argument("--public", type=Path, help="also check plot files under a model replay")
    parser.add_argument("--check", action="store_true", help="compare tables to this checkout")
    args = parser.parse_args()
    build = args.build.resolve()
    body = (build / "build.json").read_bytes()
    if (
        args.check
        and sha(body) != "8c6f1d3be9f4412cfb80c6ac0dc910780e77b9193204f015db1301a502d11715"
    ):
        raise ValueError("comparison requires the recorded build")
    manifest = json.loads(body)
    for name in (*PROFILES, "somnec2d", "somnec"):
        if sha((build / name).read_bytes()) != manifest["executables"][name]["sha256"]:
            raise ValueError(f"executable hash mismatch for {name}")
    args.out.mkdir(parents=True)
    (args.out / "build.json").write_bytes(body)
    capture(args.out, "grids.tsv", grids(build, args.out), args.check)
    capture(args.out, "probes.tsv", measurements(build, args.out), args.check)
    if args.public:
        if (args.public / "build.json").read_bytes() != body:
            raise ValueError("public cases used a different build")
        capture(args.out, "plots.tsv", plot_rows(args.public, False), args.check)
        if (args.public / "original").exists() or (args.public / "dx-raw").exists():
            capture(args.out, "raw_plots.tsv", plot_rows(args.public, True), args.check)


if __name__ == "__main__":
    main()
