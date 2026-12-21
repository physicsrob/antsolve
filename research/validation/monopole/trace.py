"""Read Hynes and Vaughan's broadband measurementSweep.csv. No reserved data."""

import argparse
import cmath
import csv
from hashlib import sha256
import math
from pathlib import Path
from urllib.request import urlopen


SOURCES = {
    "readMe.txt": (
        "66750dfc7a556800d607c7a8",
        "10457beecf3e4be30897a10eaff31ac556afe8ec48b49486ed3e1814d704650c",
    ),
    "measurementSweep.csv": (
        "66750dfb993d1500f50496ec",
        "8d3cfceacc83398df61d4cb26b35fac7e217d51ee28c8fc67c8e284fca1ab3fa",
    ),
}


def source(folder, name, fetch):
    key, digest = SOURCES[name]
    path = folder / name
    missing = not path.exists()
    if missing and fetch:
        with urlopen(f"https://osf.io/download/{key}/", timeout=45) as stream:
            data = stream.read(1000000)
    else:
        data = path.read_bytes()
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"check OSF file and version for {name}")
    if missing:
        folder.mkdir(parents=True, exist_ok=True)
        with path.open("xb") as dest:
            dest.write(data)
    return data.decode().splitlines()


def read(folder, fetch):
    note = source(folder, "readMe.txt", fetch)
    if "1.9 mm" not in note[0]:
        raise ValueError("check the reference distance in the readme")
    text = source(folder, "measurementSweep.csv", fetch)
    i = text.index("BEGIN")
    if text[i - 4 : i] != [
        "! DATA Freq,S11",
        "! FREQ UNIT Hz",
        "! XDATA UNIT Real",
        "! YDATA UNIT Imaginary",
    ]:
        raise ValueError("unexpected analyzer format")
    points = [
        (int(f), complex(float(r), float(x))) for f, r, x in csv.reader(text[i + 1 :])
    ]
    if [f for f, _ in points] != list(range(100000000, 1500000001, 875000)):
        raise ValueError("incomplete sweep")
    return [(f, g) for f, g in points if 200e6 <= f <= 1400e6]


def crossing(points, distance):
    """Locate the first rising X=0 between samples after a lossless phase shift."""
    values = []
    for f, g in points:
        corrected = g * cmath.exp(4j * math.pi * f * distance / 299792458)
        if abs(abs(corrected) - abs(g)) > 1e-14:
            raise ArithmeticError("lossless shift changed magnitude")
        z = 50 * (1 + corrected) / (1 - corrected)
        values.append((f, z))
    for (f, z), (f2, z2) in zip(values, values[1:]):
        if z.imag <= 0 < z2.imag:
            t = -z.imag / (z2 - z).imag
            return f + t * (f2 - f), (z + t * (z2 - z)).real
    raise ValueError("no rising reactance crossing")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    points = read(args.folder, args.fetch)
    f, g = min(points, key=lambda item: abs(item[1]))
    print(
        f"{len(points)} in-band samples, lowest |S11| {abs(g):.6f} at {f / 1e6:.4f} MHz"
    )
    for mm in (1.9, 0, -1.9):
        f0, r = crossing(points, mm / 1000)
        print(f"{mm:+g} mm, first rising X zero at {f0 / 1e6:.4f} MHz, R = {r:.3f} ohm")


if __name__ == "__main__":
    main()
