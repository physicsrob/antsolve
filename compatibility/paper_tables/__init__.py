"""Numeric observations from selected January 1981 Part III output tables."""

import csv
from dataclasses import dataclass
from decimal import Decimal
from pathlib import Path
import re

from compatibility.fortran.build import digest

HERE = Path(__file__).resolve().parent
FINGERPRINT = "fa3f4c1f89d7ea86859be7a008b17c4feed7dd166527cec872a366b8a72b3d32"
# Literal heading, distance to first record and field ends in the hosted listings.
# Contrary to their name, the two pattern components need not always be vertical
# and horizontal. Some tables give major and minor. Preserve their printed order.
FORMATS = {
    "feed": ("ANTENNA INPUT PARAMETERS", 4, (6, 12, 24, 36, 48, 60, 72, 84, 96, 108, 120)),
    "wire": ("CURRENTS AND LOCATION", 7, (6, 11, 20, 29, 38, 47, 60, 72, 84, 93)),
    "charge": ("CHARGE DENSITIES", 7, (6, 11, 20, 29, 38, 47, 60, 72, 84, 93)),
    "patch": ("SURFACE PATCH CURRENTS", 9, (8, 15, 22, 33, 41, 52, 60, 70, 80, 90, 100, 110, 120)),
    "pattern": ("RADIATION PATTERNS", 5, (8, 17, 28, 36, 44, 55, 64, 72, 87, 96, 111, 120)),
    "ground": ("RADIATED FIELDS NEAR GROUND", 6, (12, 21, 32, 47, 56, 70, 79, 93, 102)),
    "NE": ("NEAR ELECTRIC FIELDS", 5, (13, 24, 35, 50, 59, 73, 82, 96, 105)),
    "NH": ("NEAR MAGNETIC FIELDS", 5, (13, 24, 35, 50, 59, 73, 82, 96, 105)),
    "coupling": ("ISOLATION DATA", 5, (5, 10, 16, 23, 28, 34, 45, 61, 74, 88, 101)),
}
NAMES = {
    "feed": "tag segment V_re V_im I_re I_im Z_re Z_im Y_re Y_im power",
    "wire": "segment tag x y z length I_re I_im I_abs I_phase",
    "charge": "segment tag x y z length Q_re Q_im Q_abs Q_phase",
    "patch": "x y z t1_abs t1_phase t2_abs t2_phase x_re x_im y_re y_im z_re z_im",
    "pattern": "theta phi first_dB second_dB total_dB axial_ratio tilt sense theta_abs theta_phase phi_abs phi_phase",
    "ground": "rho phi z theta_abs theta_phase phi_abs phi_phase radial_abs radial_phase",
    "NE": "x y z Ex_abs Ex_phase Ey_abs Ey_phase Ez_abs Ez_phase",
    "NH": "x y z Hx_abs Hx_phase Hy_abs Hy_phase Hz_abs Hz_phase",
    "coupling": "tag1 ordinal1 segment1 tag2 ordinal2 segment2 max_dB load_re load_im input_re input_im",
}
FIELDS = {k: tuple(v.split()) for k, v in NAMES.items()}
TITLES = {v[0]: k for k, v in FORMATS.items()}
NUMBER = re.compile(r"[+-]?[0-9]+(?:\.[0-9]*(?:E[+-][0-9]{2})?)?")
HEADING = re.compile(r" *(?:- +){3,4}([A-Z ]+?)(?: +-){3,4} *")


@dataclass(frozen=True)
class Observation:
    example: int
    section: int
    kind: str
    row: int
    page: int
    scan_y: int
    values: tuple

    @property
    def key(self):
        return self.example, self.section, self.kind, self.row


def value(kind, field, s):
    if field == "sense":
        if s not in ("_", "LINEAR", "LEFT", "RIGHT"):
            raise ValueError(f"invalid polarization {s!r}")
        return s
    if kind == "feed" and field == "segment" and re.fullmatch(r"\*[0-9]+", s):
        return s  # The asterisk marks the discontinuity source in example 2.
    if not NUMBER.fullmatch(s):
        raise ValueError(f"invalid {kind} {field} {s!r}")
    return Decimal(s)


def paper():
    file = HERE / "observations.tsv"
    if digest(file) != FINGERPRINT:
        raise ValueError("review changes to the Part III observations")
    result = []
    with file.open(encoding="ascii", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            values = tuple(r["values"].split())
            kind = r["kind"]
            for field, s in zip(FIELDS[kind], values, strict=True):
                if s != "?":
                    value(kind, field, s)
            result.append(
                Observation(
                    int(r["example"]),
                    int(r["section"]),
                    kind,
                    int(r["row"]),
                    int(r["page"]),
                    int(r["scan_y"]),
                    values,
                )
            )
    return tuple(result)


def numbers(kind, line):
    ends = FORMATS[kind][2]
    if len(line) != ends[-1]:
        raise ValueError(f"{kind} record has {len(line)} columns instead of {ends[-1]}")
    out = []
    for field, a, b in zip(FIELDS[kind], (0,) + ends[:-1], ends, strict=True):
        s = line[a:b].strip()
        if field == "sense" and not s:
            s = "_"
        if kind == "feed" and field == "segment" and s.startswith("*"):
            s = "*" + s[1:].lstrip()
        value(kind, field, s)
        out.append(s)
    return tuple(out)


def records(report, example):
    """Extract whole sections. Additional rows must not silently disappear."""
    section = 0
    lines = report.splitlines()
    for i, line in enumerate(lines):
        match = HEADING.fullmatch(line)
        if not match or match[1] not in TITLES:
            continue
        kind = TITLES[match[1]]
        section += 1
        pos = i + FORMATS[kind][1]
        row = 0
        while pos < len(lines) and lines[pos].strip():
            row += 1
            if kind == "patch" and lines[pos - 1].strip() != str(row):
                raise ValueError(f"unexpected patch index before {lines[pos]!r}")
            yield (example, section, kind, row), numbers(kind, lines[pos])
            pos += 1
            if kind == "patch" and pos < len(lines) and lines[pos].strip():
                if (
                    lines[pos].strip() != str(row + 1)
                    or pos + 1 >= len(lines)
                    or not lines[pos + 1].strip()
                ):
                    raise ValueError("missing or malformed patch pair")
                pos += 1
        if not row or pos >= len(lines):
            raise ValueError(f"empty or incomplete {kind} section")
