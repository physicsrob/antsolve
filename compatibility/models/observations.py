"""Extract only the quantities covered by this published-checkpoint study."""

import re

from experiments.check_reports import numbers, ports

from .corpus import sha

NX = re.compile(r"(?m)^ \*+ DATA CARD NO\.\s*\d+\s+NX\s.*$")
EN = re.compile(r"(?m)^ \*+ DATA CARD NO\.\s*\d+\s+EN\s")
TRAILER = re.compile(r"(?m)^ RUN TIME =\s*\d+\.\d+\s*\Z")


def numeric_body(report):
    """Compare the single-job raw/canonical pairs on the same build."""
    _, sep, body = report.partition("STRUCTURE SPECIFICATION")
    if not sep:
        raise ValueError("missing structure")
    return sha(
        "\n".join(
            line for line in body.splitlines() if not line.lstrip().startswith(("FILL=", "RUN TIME ="))
        ).encode("ascii")
    )


def shape(report, jobs):
    chunks = NX.split(report)
    if len(chunks) != jobs or len(EN.findall(report)) != 1 or not TRAILER.search(report):
        raise ValueError("missing NX, EN or run-time trailer")
    shapes = []
    for part in chunks:
        (segments,) = re.findall(r"TOTAL SEGMENTS USED=\s*(\d+)", part)
        (patches,) = re.findall(r"TOTAL PATCHES USED=\s*(\d+)", part) or ["0"]
        shapes.append(f"{segments}/{patches}")
    return "|".join(shapes)


def _rows(job, title, occurrence):
    """First uninterrupted numeric block under this exact heading."""
    block = job.split(title)[occurrence]
    seen = False
    for line in block.splitlines():
        if re.match(r"^\s*-?\d", line):
            seen = True
            yield numbers(line)
        elif seen:
            return


def observed(job, item):
    where = list(map(float, item["location"].split(",")))
    metric = item["metric"]
    n = int(item["occurrence"])
    if metric == "Z_ohm":
        tag, segment, z = list(ports(job))[n - 1]
        if [tag, segment] != where:
            raise ValueError(f"wrong feed for {item['id']}")
        return z
    if metric == "receiving_norm_A":
        section = job.split("NORMALIZED RECEIVING PATTERN")[n]
        factor = numbers(section.split("NORMALIZATION FACTOR=")[1].splitlines()[0])[0]
        return factor
    if metric == "average_gain":
        line = job.split("AVERAGE POWER GAIN=")[n].splitlines()[0]
        gain, solid_angle = numbers(line)
        if [solid_angle] != where:
            raise ValueError("unexpected integration region")
        return gain
    title, column = {
        "max_coupling_dB": ("- - COUPLING BETWEEN", 6),
        "gain_dB": ("RADIATION PATTERNS", 4),
        "scattering_dB": ("RADIATION PATTERNS", 4),
        "Ez_V_per_m": ("NEAR ELECTRIC FIELDS", 7),
        "Hy_A_per_m": ("NEAR MAGNETIC FIELDS", 5),
    }[metric]
    rows = _rows(job, title, n)
    if metric == "max_coupling_dB":
        (row,) = (r for r in rows if [r[2], r[5]] == where)
    else:
        (row,) = (r for r in rows if r[: len(where)] == where)
    return row[column]


def compare(job, item):
    value = observed(job, item)
    expected = complex(float(item["value"]), float(item["imag"]) if item["imag"] != "-" else 0)
    delta = abs(value - expected)
    db = item["metric"].endswith("_dB")
    if db and value == -999.99:
        return (value, "", "", "floor")
    error = delta if db else delta / abs(expected)
    status = "review" if error > (0.05 if db else 0.001) else "within"
    return (value.real, value.imag if item["imag"] != "-" else "", format(error, ".7g"), status)
