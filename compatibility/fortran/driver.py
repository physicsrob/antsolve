"""Isolated, bounded runs for the repository's audited straight-wire fixtures.

The preflight covers hazards exercised by those fixtures. It is neither a
general-purpose NEC validator nor a sandbox for untrusted input files.
"""

import json
import math
import os
import re
import struct
import subprocess
from dataclasses import dataclass
from pathlib import Path

from .build import digest, sha


@dataclass(frozen=True)
class Profile:
    solver: str
    generator: str
    table: str
    style: str
    grid_kind: str


FREE = Profile("nec2d", "somnec2d", "SOM2D.NEC", "free", "d")
FIXED = Profile("nec81", "somnec", "fort.21", "fixed", "f")
PROFILES = (FREE, FIXED)
DX = Profile("nec2dx", "somnec2d", "SOM2D.NEC", "free", "d")
# A separate diagnostic linked to the restored fixed-column reads. The
# double-precision SOMNEC and bounds remain those of NEC2DX.
I3 = Profile("nec2dx-i3", "somnec2d", "SOM2D.NEC", "fixed", "d")
CONTROL = Profile("nec81_30", "somnec", "fort.21", "fixed", "f")
INPUT = b"case.nec\ncase.out\n"
CARDS = set("GW GE GN FR EX RP XQ NE LD EK PQ TL NT PT NH NX KH EN".split())


class Guarded(ValueError):
    """Reject a case before passing bytes to a legacy process."""


@dataclass(frozen=True)
class Ground:
    eps: float
    sigma: float
    mhz: float

    def stdin(self, profile):
        fields = [str(v) for v in (self.eps, self.sigma, self.mhz, 0)]
        if profile.generator == "somnec2d":
            return (" ".join(fields) + "\n").encode()
        return ("\n".join(fields + [profile.table]) + "\n").encode()


def _fields(line, profile):
    key = line[:2]
    if key not in CARDS:
        raise Guarded(f"outside fixture subset: {key}")
    n = 2 if key in ("GW", "GE") else 4
    if profile in (FIXED, CONTROL) and key == "NX":
        raise Guarded("Sun-4 NX reopens the existing output with STATUS NEW")
    if len(line) > 80:
        raise Guarded("over 80 input columns")
    if profile.style == "free":
        # An active token at column 80 reaches an undefined TOLCOL in NEC2D.
        # The later NEC2DX archive spells TOTCOL correctly.
        # Parsing a real without a decimal may also append one to BUFFER*20.
        data = line.partition("!")[0]
        if profile == FREE and len(data) == 80 and data[-1] not in " ,":
            raise Guarded("token ends at column 80")
        tokens = data[2:].replace(",", " ").split()
        if len(tokens) > (9 if n == 2 else 10):
            raise Guarded("field count exceeds card capacity")
        for j, token in enumerate(tokens):
            if len(token) + (j >= n and "." not in token) > 20:
                raise Guarded("token exceeds 20-byte parser buffer")
        tokens += ["0"] * (10 - len(tokens))
    else:
        # The repository serialization has an I3 tag. Inspect before widening.
        starts = [2, *range(5, 5 * n + 1, 5), *range(5 * n + 10, 81, 10)]
        tokens = [line[a:b].replace(" ", "") or "0" for a, b in zip(starts, starts[1:])]
        if key in ("GN", "FR"):
            # This suite writes explicit decimal points in all nonblank fields.
            if any(x != "0" and "." not in x for x in tokens[n:]):
                raise Guarded("implicit decimal in a ground or frequency field")
    integers = [int(x) for x in tokens[:n]]
    values = [float(x.replace("D", "E")) for x in tokens[n:]]
    if not all(map(math.isfinite, values)):
        raise Guarded("nonfinite number")
    return key, integers, values


def prepare(original, profile, *, native_capacity=False):
    """Return actual input bytes and optional one-frequency ground request."""
    if profile not in (*PROFILES, DX, I3, CONTROL):
        raise ValueError("unknown reference profile")
    if any(b < 32 or b > 126 for b in original.replace(b"\r\n", b"").replace(b"\n", b"")):
        raise Guarded("expected printable ASCII records delimited by LF or CRLF")
    output = []
    segments = sources = loads = networks = 0
    sweep_count, normalized = 1, False
    soils, frequencies = [], []
    ports = set()
    for line in original.decode("ascii").splitlines(keepends=True):
        if line[:2] in ("CM", "CE"):
            output.append(line)
            continue
        key, i, f = _fields(line.rstrip("\r\n"), profile)
        if key == "GW":
            if i[1] <= 0:
                raise Guarded("nonpositive wire segmentation")
            segments += i[1]
        elif key == "GE" and profile in (FIXED, CONTROL) and f and f[0] > 0:
            # Sun-4 DATAGN would write to the caller's IRESRV parameter.
            raise Guarded("positive GE F1 would assign to a storage constant")
        elif key == "FR":
            frequencies.append((i[1], f[0]))
            sweep_count = i[1]
        elif key == "GN":
            soils.append((i[0], f[0], f[1]))
        elif key == "EX":
            sources += 1
            if i[0] in (0, 5):
                normalized = bool(i[3] % 10)
        elif key in ("XQ", "RP"):
            # These are the sweep triggers in the audited fixture subset.
            # FNORM has 200 slots. Output reads four values at stride five.
            if sweep_count > 40 and normalized:
                raise Guarded("normalized sweep exceeds 40 safe impedance rows")
            sweep_count = 1
        elif key == "NX":
            sweep_count, normalized = 1, False
        elif key == "LD":
            loads += 1
        elif key in ("NT", "TL"):
            networks += 1
            ports.add(tuple(i[:2]))
            ports.add(tuple(i[2:]))
        if profile in (FIXED, CONTROL) and key in ("GW", "GE"):
            # NEC-81 Sun-4 geometry uses A2,I4,I5,7F10.5. Leave controls intact.
            line = key + " " + line[2:]
        output.append(line)
    # The pilot deliberately uses a common in-core bound. NEC2DX and
    # the derived I3 reader declare MAXSEG=MAXMAT=5000 in their include.
    limit = 5000 if native_capacity and profile in (DX, I3) else 1000
    if not 1 <= segments <= limit:
        raise Guarded(f"{segments} segments outside 1..{limit}")
    if len(ports) > 30:
        raise Guarded("network terminal count exceeds 30")
    if max(sources, loads, networks) > 30:
        raise Guarded("source, load or network count exceeds 30")
    if networks and profile == FIXED:
        raise Guarded("Sun-4 network storage mismatch")
    if not networks and profile == CONTROL:
        raise Guarded("capacity control is for network cases only")
    ground = None
    if any(gn == 2 for gn, _, _ in soils):
        if len(soils) != 1 or len(frequencies) != 1 or frequencies[0][0] != 1:
            raise Guarded("GN 2 requires a single soil and one explicit frequency per run")
        _, eps, sigma = soils[0]
        mhz = frequencies[0][1]
        if eps <= 0 or sigma <= 0 or mhz <= 0:
            raise Guarded("expected positive soil parameters and frequency")
        ground = Ground(eps, sigma, mhz)
    return "".join(output).encode("ascii"), ground


def verify_grid(blob, profile, ground):
    """Check the compiler-specific unformatted record, shape and complex soil."""
    # Three complex grids AR1, AR2, AR3. Each has 4 components, followed by
    # complex EPSCF, four three-element real vectors and two integer triples.
    count = (11 * 10 + 17 * 5 + 9 * 8) * 4
    kind = profile.grid_kind
    payload = (2 * count + 2 + 12) * struct.calcsize(kind) + 6 * 4
    marker = struct.pack("=i", payload)
    if len(blob) != payload + 8 or blob[:4] != marker or blob[-4:] != marker:
        raise ValueError("unexpected SOMNEC record framing or precision")
    if struct.unpack("=6i", blob[-28:-4]) != (11, 17, 9, 10, 5, 8):
        raise ValueError("unexpected grid dimensions")
    data = struct.unpack(f"={2 * count + 14}{kind}", blob[4:-28])
    if not all(map(math.isfinite, data)):
        raise ValueError("nonfinite SOMNEC grid")
    eps = complex(*data[2 * count : 2 * count + 2])
    expected = complex(ground.eps, -ground.sigma * 299.8 / ground.mhz * 59.96)
    if abs(eps / expected - 1) > 1e-6:
        raise ValueError("SOMNEC table is for a different soil or frequency")


def invoke(path, data, directory, timeout=20):
    """Retain stdout, stderr, input and status separately, including failures."""
    stem = directory / path.name
    stem.with_suffix(".stdin").write_bytes(data)
    with (
        stem.with_suffix(".stdout").open("wb") as stdout,
        stem.with_suffix(".stderr").open("wb") as stderr,
    ):
        try:
            result = subprocess.run(
                [path],
                input=data,
                cwd=directory,
                stdout=stdout,
                stderr=stderr,
                timeout=timeout,
                env={"LC_ALL": "C", "LANG": "C", "PATH": os.defpath},
            )
        except subprocess.TimeoutExpired:
            stem.with_suffix(".status").write_text("timeout\n")
            raise
    stem.with_suffix(".status").write_text(f"{result.returncode}\n")
    result.check_returncode()


def execute(build, directory, profile, original, *, native_capacity=False):
    deck, ground = prepare(original, profile, native_capacity=native_capacity)
    build = Path(build).resolve()
    manifest = json.loads((build / "build.json").read_text())
    executables = [profile.solver] + ([profile.generator] if ground else [])
    for name in executables:
        if digest(build / name) != manifest["executables"][name]["sha256"]:
            raise ValueError(f"unexpected executable hash for {name}")
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=False)
    (directory / "case.nec").write_bytes(deck)
    if ground:
        invoke(build / profile.generator, ground.stdin(profile), directory)
        verify_grid((directory / profile.table).read_bytes(), profile, ground)
    if native_capacity and profile in (DX, I3):
        invoke(build / profile.solver, INPUT, directory, timeout=120)
    else:
        invoke(build / profile.solver, INPUT, directory)
    listing = (directory / "case.out").read_bytes()
    # A legacy STOP may return success even for a malformed deck or grid.
    if not re.search(rb"(?m)^ \*+ DATA CARD NO\.\s*\d+\s+EN\s", listing) or not re.search(
        rb"(?m)^ RUN TIME =\s*\d+\.\d+\s*\Z", listing
    ):
        raise ValueError("early stop or missing EN/trailer. See case.out and process logs")
    if ground and b"SOMMERFELD SOLUTION" not in listing:
        raise ValueError("missing requested ground solution")
    indexes = {p.name: digest(p) for p in sorted(directory.iterdir()) if p.is_file()}
    indexes["input_before_adaptation"] = sha(original)
    indexes["build.json"] = digest(build / "build.json")
    (directory / "hashes.json").write_text(json.dumps(indexes, indent=2) + "\n")
    return listing.decode("ascii")
