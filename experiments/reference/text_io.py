"""Call the existing PyNEC C++ geometry parser and write numeric tables.

The installed library handles just geometry lines in this experiment. The
control cards take the same fixture reader and PyNEC API path as roundtrip.
The traditional and C++ report formats are different targets.
"""

import csv
import ctypes as ct
import hashlib
import importlib.util
import re
from pathlib import Path

import numpy as np

from ..check_reports import check, load_pack, passed
from . import cpp_rows
from .deck import fields, parse
from .engine import prepare
from .external import ports
from .height_sweep import BASE as HEIGHTS
from .height_sweep import cases as height_cases
from .listing import solve_deck
from .models import MODELS, RESULTS, ROOT, corpus
from .nbs import PREFIX, decks
from .networks import BASE as NETWORKS
from .networks import cases as network_cases
from .probe import SHA


class TextIO:
    def __init__(self):
        path = Path(importlib.util.find_spec("_PyNEC").origin)
        if hashlib.sha256(path.read_bytes()).hexdigest() != SHA:
            raise RuntimeError("This diagnostic only supports the pinned PyNEC build")
        import PyNEC

        self.lib = ct.CDLL(str(ROOT / ".build/text_io.so"))
        self.lib.parse_record.argtypes = [
            ct.c_char_p,
            ct.c_void_p,
            ct.c_char_p,
            ct.c_char_p,
            ct.POINTER(ct.c_int),
            ct.POINTER(ct.c_double),
        ]
        self.lib.write_section.argtypes = [
            ct.c_char_p,
            ct.c_void_p,
            ct.c_int,
            ct.c_char_p,
            ct.c_int,
        ]
        self.path = bytes(path)
        self.api = PyNEC
        self.reader = PyNEC.nec_context()
        self.geometry = self.reader.get_geometry()

    def card(self, line):
        if line[:2] not in ("GW", "GE") or len(line) > 80 or not line.isascii():
            raise ValueError("Only generated wire geometry records")
        key = ct.create_string_buffer(8)
        i, f = (ct.c_int * 2)(), (ct.c_double * 7)()
        rc = self.lib.parse_record(self.path, int(self.geometry.this), line.encode(), key, i, f)
        if rc < 0:
            raise RuntimeError("Geometry symbol unavailable")
        if rc:
            return None
        return key.value.decode(), i[:], f[:]

    def report(self, model):
        context = prepare(self.api, model)
        nt = 61 if model.ground == -1 else 31
        context.rp_card(0, nt, 60, 0, 0, 0, 0, 0.0, 0.0, 3.0, 6.0, 0.0, 0.0)
        sections = []
        for idx, obj in enumerate(
            (
                context.get_input_parameters(0),
                context.get_structure_currents(0),
                context.get_radiation_pattern(0),
            )
        ):
            buf = ct.create_string_buffer(1024 * 1024)
            rc = self.lib.write_section(self.path, int(obj.this), idx, buf, len(buf))
            if rc <= 0:
                raise RuntimeError(f"Result writer error {idx} {rc}")
            sections.append(buf.value.decode())
        return sections


def paths():
    for style in ("free", "fixed"):
        folder = MODELS if style == "free" else MODELS.parent / style
        for name, _ in corpus():
            yield "core", name, style, folder / (name + ".nec")
        for name, _ in decks():
            yield "nbs", name, style, PREFIX / style / (name + ".nec")
        for name, _ in height_cases():
            yield "height", name, style, HEIGHTS / style / (name + ".nec")
        for name, _, _ in network_cases():
            yield "network", name, style, NETWORKS / style / (name + ".nec")
        yield "guide", "example1", style, MODELS.parent / f"guide/example1_{style}.nec"


def geometry(io):
    for family, name, style, path in paths():
        good = wrong = rejected = 0
        for line in path.read_text().splitlines():
            if line[:2] not in ("GW", "GE"):
                continue
            target = fields(line, style)
            actual = io.card(line)
            if actual is None:
                rejected += 1
            elif target != actual:
                wrong += 1
            else:
                good += 1
        yield dict(
            family=family,
            name=name,
            style=style,
            identical=good,
            different=wrong,
            exception=rejected,
        )


def numerical(section):
    return [row for row in section.splitlines() if re.match(r"^\s*\d", row)]


def compare(io, text, expected=None):
    model = parse(text, "free")
    sections = io.report(model)
    a = [numerical(s) for s in sections]
    n = (len(model.sources), model.n, (61 if model.ground == -1 else 31) * 60)
    if tuple(map(len, a)) != n:
        raise ValueError(f"Missing results {n} {list(map(len, a))}")
    screen = {}
    if expected:
        screen = check("".join(sections), expected, model.ground)
        if not passed(screen):
            raise ValueError(f"Portable checker failed: {screen}")
    read = list(ports("".join(sections)))
    if len(read) != n[0]:
        raise ValueError("External report adapter missed an input")
    widths = [set(map(len, r)) for r in a]
    obs = dict(
        ports=n[0],
        segments=n[1],
        directions=n[2],
        port_width=max(widths[0]),
        current_width=max(widths[1]),
        pattern_width=max(widths[2]),
        varied_width=any(len(w) > 1 for w in widths),
        inputs_equal="",
        currents_equal="",
        patterns_equal="",
        gain_equal="",
        significant="",
        sense_diff="",
        major_max_db="",
        minor_max_db="",
        axial_max="",
        tilt_max_deg="",
        tilt_different="",
        tilt_vs_unrounded_deg="",
        port_max_rel="",
        gain_max_db="",
        current_numeric_equal="",
        printed_field_rel="",
        tilt_sign_zero="",
        gain_outlier_theta="",
        gain_outlier_phi="",
        gain_outlier_reference="",
        gain_outlier_candidate="",
    )
    for k in ("V_rel", "I_rel", "Z_rel", "P_rel", "peak_db", "sky_abs"):
        obs["screen_" + k] = screen.get(k, "")
    if model.ground == 2:
        return obs
    result = solve_deck(text)
    b = cpp_rows.rows(result)
    for index, key in enumerate(("inputs_equal", "currents_equal", "patterns_equal")):
        obs[key] = sum(x == y for x, y in zip(a[index], b[index], strict=True))
    # A signed zero in the printed Cartesian location can break a byte test.
    obs["current_numeric_equal"] = sum(
        list(map(float, x.split())) == list(map(float, y.split()))
        for x, y in zip(a[1], b[1], strict=True)
    )
    tags = np.repeat([w.tag for w in model.wires], [w.n for w in model.wires])
    errors = []
    for (tag, seg, z), idx, (_, _, v) in zip(read, result.feeds, model.sources, strict=True):
        if seg != idx + 1 or tag != tags[idx]:
            raise ValueError("Wrong source number")
        errors.append(abs(z / (v / result.current[idx]) - 1))
    obs["port_max_rel"] = max(errors)
    if obs["varied_width"]:
        raise ValueError(f"Inconsistent widths: {widths}")
    for line, other in zip(a[2], b[2], strict=True):
        if line[:18] != other[:18]:
            raise ValueError("Pattern ordering")

    def col(i, j):
        return (np.array([float(x[i:j]) for x in z[2]]) for z in (a, b))

    gain, other = col(37, 46)
    mask = gain > max(gain) - 60
    obs["significant"] = mask.sum()
    obs["gain_equal"] = (gain == other).sum()
    obs["gain_max_db"] = abs(gain[mask] - other[mask]).max()
    if np.any(gain != other):
        k = abs(gain - other).argmax()
        obs.update(
            gain_outlier_theta=float(a[2][k][:8]),
            gain_outlier_phi=float(a[2][k][8:18]),
            gain_outlier_reference=gain[k],
            gain_outlier_candidate=other[k],
        )

    def components(start):
        mag, mag_b = col(start, start + 12)
        phase, phase_b = col(start + 12, start + 22)
        return mag * np.exp(1j * np.deg2rad(phase)), mag_b * np.exp(1j * np.deg2rad(phase_b))

    expected, computed = np.asarray([components(75), components(97)]).transpose(1, 0, 2)
    obs["printed_field_rel"] = np.linalg.norm(computed - expected) / np.linalg.norm(expected)
    major, major_b = col(18, 28)
    minor, minor_b = col(28, 37)
    obs["major_max_db"] = abs(major[mask] - major_b[mask]).max()
    good = minor > max(gain) - 60
    if np.any(good):
        obs["minor_max_db"] = abs(minor[good] - minor_b[good]).max()
    axial, axial_b = col(46, 58)
    obs["axial_max"] = abs(axial[mask] - axial_b[mask]).max()
    tilt, tilt_b = col(58, 68)
    obs["tilt_sign_zero"] = sum(
        x[58:68] != y[58:68] and float(x[58:68]) == float(y[58:68]) == 0
        for x, y in zip(a[2], b[2], strict=True)
    )
    delta = (tilt - tilt_b + 90) % 180 - 90
    keep = mask & (axial < 0.9999)
    obs["tilt_max_deg"] = abs(delta[keep]).max()
    obs["tilt_different"] = np.count_nonzero(abs(delta[keep]) > 1e-10)
    continuous = cpp_rows.polarizations(result.et, result.ep, result.pin)[4].T.ravel()
    obs["tilt_vs_unrounded_deg"] = abs(((tilt - continuous + 90) % 180 - 90)[keep]).max()
    kinds, kinds_b = (np.array([r[68:75].strip() for r in z[2]]) for z in (a, b))
    obs["sense_diff"] = int(np.sum((kinds != kinds_b) & mask))
    return obs


def reports(io):
    references = load_pack(MODELS.parent, "free")
    for family, name, style, path in paths():
        if style == "free" and family in ("core", "nbs"):
            expected = references[name][1] if family == "core" else None
            row = dict(family=family, name=name, **compare(io, path.read_text(), expected))
            print(
                name,
                row["inputs_equal"],
                row["currents_equal"],
                row["patterns_equal"],
                row["sense_diff"],
                flush=True,
            )
            yield row


if __name__ == "__main__":
    io = TextIO()
    for name, study in [("cpp_geometry", geometry), ("cpp_reports", reports)]:
        with (RESULTS / f"{name}.csv").open("w") as f:
            for i, row in enumerate(study(io)):
                if not i:
                    w = csv.DictWriter(f, row.keys())
                    w.writeheader()
                w.writerow(row)
                f.flush()
