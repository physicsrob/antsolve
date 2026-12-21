"""Verify external file identities and locate shared wording. Never import upstream code."""

import argparse
from collections import defaultdict
import csv
from email.parser import BytesHeaderParser
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import re
import tarfile
import zipfile

from inventory import wheel_files

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]


def verified(path, digest):
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != digest:
        raise ValueError(f"unexpected hash for {path}")
    return raw


def sources(directory, printed):
    with (HERE / "pins.tsv").open(encoding="utf-8") as f:
        files = {
            row["name"]: verified(directory / row["name"], row["sha256"])
            for row in csv.DictReader(f, delimiter="\t")
        }
    (wheel,) = (name for name in files if name.endswith(".whl"))
    pynec = wheel_files(BytesIO(files[wheel]))
    reference = json.loads((ROOT / "benchmarks/environment.json").read_bytes())[
        "reference"
    ]
    if sha256(pynec[reference["module"]]).hexdigest() != reference["sha256"]:
        raise ValueError("PyNEC binary differs from the measured engine")
    info = "pynec-2.4.1.dist-info/"
    metadata = BytesHeaderParser().parsebytes(pynec[info + "METADATA"])
    licence = pynec[info + "licenses/" + metadata["License-File"]]
    print(
        "PyNEC",
        metadata["License-Expression"],
        licence.splitlines()[1].decode().strip(),
    )
    texts = {
        name: raw for name, raw in files.items() if name.endswith((".cpp", ".h", ".f"))
    }
    with tarfile.open(fileobj=BytesIO(files["pynec-2.4.1.tar.gz"])) as t:
        if licence != t.extractfile("pynec-2.4.1/LICENCE.txt").read():
            raise ValueError("different PyNEC licence texts")
        for name, content in texts.items():
            if name.endswith((".cpp", ".h")):
                if content != t.extractfile("pynec-2.4.1/necpp_src/src/" + name).read():
                    raise ValueError(f"PyNEC sources differ from upstream for {name}")
                print(name, "identical")
    with zipfile.ZipFile(BytesIO(files["nec2dx_src.zip"])) as z:
        for name in ("nec2dx.f", "somnec2d.for"):
            texts[name] = z.read(name)
    if printed:
        record = json.loads((ROOT / "compatibility/printed/build.json").read_bytes())
        for name, digest in record["source_sha256"].items():
            texts[name + ".f"] = verified(printed / (name + ".f"), digest)
    return texts


def windows(raw):
    """Six consecutive words over up to three lines, ignoring single-letter tokens."""
    words = []
    for i, line in enumerate(raw.decode("utf-8", "replace").lower().splitlines(), 1):
        # Hollerith lengths can abut the first character of printed headings.
        line = re.sub(r"\d+h(?=[a-z])", " ", line)
        words.extend((i, w) for w in re.findall("[a-z]{2,}", line))
    for offset in range(len(words) - 5):
        window = words[offset : offset + 6]
        if window[-1][0] - window[0][0] <= 2:
            key = " ".join(w for _, w in window)
            if len(key) >= 30:
                yield key, window[0][0]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("sources", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument(
        "--printed", type=Path, help="verified 1981 transcription directory"
    )
    args = parser.parse_args()
    index = defaultdict(set)
    for source, raw in sources(args.sources, args.printed).items():
        for key, line in windows(raw):
            index[key].add(f"{source}:{line}")

    (wheel,) = args.candidate.glob("nec_neo-*.whl")
    matches = defaultdict(set)
    for name, data in wheel_files(wheel).items():
        if name.startswith("necneo/"):
            for key, line in windows(data):
                if key in index:
                    matches[name, line].update(index[key])
    args.output.mkdir(exist_ok=True, parents=True)
    with (args.output / "review.tsv").open("w", encoding="utf-8") as f:
        print("wheel_member", "start_line", "source_locations", sep="\t", file=f)
        for (name, line), locations in sorted(matches.items()):
            print(name, line, " ".join(sorted(locations)), sep="\t", file=f)


if __name__ == "__main__":
    main()
