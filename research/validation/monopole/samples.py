"""Verify Table 2 files by hash and retain only the two interpolation brackets."""

import argparse
from bisect import bisect_right
from concurrent.futures import ThreadPoolExecutor
import csv
from hashlib import sha256
import json
from math import isfinite
from pathlib import Path
from urllib.request import urlopen

from ..paired.native import emit, rows

HERE = Path(__file__).resolve().parent
OFFSET = "66750e19993d1500f5049702"
OFFSET_HASH = "e364038aeeb5e9f7490cf0378b114d4a73d1c8b4f127c859f46aae0f335f5785"
FOLDER = "https://api.osf.io/v2/nodes/pke4b/files/osfstorage/66750db87a556800d607c774/?page%5Bsize%5D=100"
RADIUS = {"100": "0.2", "187": "0.374", "300": "0.6"}
# The physical disk radius is in cm in the filenames. The rod length is in mm.
LAST = {"600": "0.9", "857": "1.286", "1200": "1.8"}


def local(folder, key, url, fetch, digest=None):
    path = folder / key
    if path.is_file() or not fetch:
        raw = path.read_bytes()
    else:
        with urlopen(url, timeout=45) as stream:
            raw = stream.read(2_000_000)
    if digest is not None and sha256(raw).hexdigest() != digest:
        raise ValueError(f"unexpected file contents for {key}")
    if not path.exists():
        folder.mkdir(exist_ok=True, parents=True)
        with path.open("xb") as file:
            file.write(raw)
    return raw.decode("utf-8-sig")


def source(folder, key, digest, fetch):
    return local(folder, key + ".csv", f"https://osf.io/download/{key}/", fetch, digest)


def manifest(folder, fetch=False):
    geometry = rows(HERE / "reserve.csv")
    index = json.loads(local(folder, "manifest.json", FOLDER, fetch))
    files = {a["id"]: a["attributes"] for a in index["data"]}
    if index["links"]["next"] or len(files) != 19:
        raise ValueError("review the OSF folder membership")
    check = files[OFFSET]
    if check["current_version"] != 1 or check["extra"]["hashes"]["sha256"] != OFFSET_HASH:
        raise ValueError("review a possible correction to the reported offsets")
    offsets = list(csv.reader(source(folder, OFFSET, OFFSET_HASH, fetch).splitlines()))
    if [line[0] for line in offsets[3:]] != ["0.2", "0.374", "0.6", "0.9", "1286", "1.8"]:
        raise ValueError("review the ground radius order")
    for r in geometry:
        key = r["OSF_id"]
        meta = files[key]
        if meta["extra"]["hashes"]["sha256"] != r["sha256"]:
            raise ValueError(f"file changed for {key}")
        size = RADIUS.get(r["disk_mm"], LAST[r["filename_MHz"]])
        freq = float(r["filename_MHz"]) / 1000
        length = float(r["length_mm"]) / {"600": 500, "857": 350, "1200": 250}[r["filename_MHz"]]
        name = (
            f"len={length:g},phyLen={r['length_mm']},GND={size},"
            f"phyGND={float(r['disk_mm']) / 10:g},freq={freq:g}GHz.csv"
        )
        if name != meta["name"]:
            raise ValueError(f"geometry mismatch for {key}")
        label = "1286" if size == "1.286" else size
        (record,) = [line for line in offsets[3:] if line[0] == label]
        if float(record[offsets[2].index(f"{length:g}")]) != float(r["offset_mm"]):
            raise ValueError(f"offset mismatch for {key}")
    return geometry


def parse(text):
    lines = text.splitlines()
    first = lines.index("BEGIN")
    if lines[first - 4 : first] != [
        "! DATA Freq,S11",
        "! FREQ UNIT Hz",
        "! XDATA UNIT Real",
        "! YDATA UNIT Imaginary",
    ]:
        raise ValueError("expected complex reflection in hertz")
    data = [(int(f), complex(float(x), float(y))) for f, x, y in csv.reader(lines[first + 1 :])]
    if not data or any(not isfinite(abs(z)) for _, z in data):
        raise ValueError("nonfinite or empty trace")
    freqs = [f for f, _ in data]
    if freqs != sorted(set(freqs)):
        raise ValueError("nonmonotonic trace")
    return freqs, data


def brackets(row, text):
    freqs, data = parse(text)
    for role in ("table", "filename"):
        mhz = float(row[role + "_MHz"])
        f = round(mhz * 1e6)
        i = bisect_right(freqs, f)
        if not 0 < i < len(data):
            raise ValueError(f"outside measurement sweep at {mhz}")
        (f0, a), (f1, b) = data[i - 1 : i + 1]
        yield dict(
            OSF_id=row["OSF_id"],
            role=role,
            MHz=mhz,
            lo_Hz=f0,
            lo_re=a.real,
            lo_im=a.imag,
            hi_Hz=f1,
            hi_re=b.real,
            hi_im=b.imag,
        )


def collect(folder, fetch=False):
    geometry = manifest(folder, fetch)

    def one(row):
        raw = source(folder, row["OSF_id"], row["sha256"], fetch)
        return list(brackets(row, raw))

    with ThreadPoolExecutor(max_workers=3) as pool:
        for pair in pool.map(one, geometry):
            yield from pair


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    cli.add_argument("--fetch", action="store_true")
    cli.add_argument("--metadata", action="store_true", help="check identities without reading S11")
    args = cli.parse_args()
    if args.metadata:
        print(len(manifest(args.folder, args.fetch)), "geometries verified")
    else:
        emit(collect(args.folder, args.fetch))
