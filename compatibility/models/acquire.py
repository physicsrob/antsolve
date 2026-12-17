"""Verify pinned sources and optionally materialize only the named data files."""

import argparse
import io
import subprocess
import tarfile
import urllib.request
from pathlib import Path

from .corpus import HERE, fingerprint, records, serialize, sha, table, wrapped


def source(row, cache, fetch=False):
    path = cache / row["file"]
    missing = not path.exists()
    size = int(row["bytes"])
    if missing and fetch:
        with urllib.request.urlopen(row["url"], timeout=45) as response:
            data = response.read(size + 1)
    else:
        data = path.read_bytes()
    if len(data) != size or sha(data) != row["sha256"]:
        raise ValueError(f"source identity mismatch: {path}")
    if missing:
        cache.mkdir(parents=True, exist_ok=True)
        with path.open("xb") as file:
            file.write(data)
    return data


def members(data, wanted):
    """No extractall, filenames supplied only by the inventory, no links."""
    selected = {}
    with tarfile.open(fileobj=io.BytesIO(data), mode="r:*") as archive:
        for item in archive:
            name = item.name.removeprefix("./")
            if name in wanted:
                if not item.isreg() or item.size > 2_000_000 or name in selected:
                    raise ValueError(f"unexpected archive entry: {name}")
                selected[name] = archive.extractfile(item).read()
    if set(selected) != set(wanted):
        raise ValueError(f"archive missing {set(wanted) - set(selected)}")
    return selected


def originals(cache, fetch=False):
    """Verify 26 original inputs and six joined spans. Do not run any decks."""
    cases = table("cases.tsv")
    result = {}
    for row in table("sources.tsv"):
        key = row["source"]
        if key == "xnec2c":
            continue
        blob = source(row, cache, fetch)
        group = [item for item in cases if item["source"] == key]
        if key == "nec81":
            blob = subprocess.check_output(["gzip", "-dc"], input=blob)
        if key in ("udel", "nec81"):
            archive = members(blob, {item["locator"] for item in group})
        else:
            archive = {row["file"]: blob}
        for item in group:
            name = item["name"]
            if item["source_form"] == "manual":
                # No electronic input in this source. Whole-PDF pin only.
                continue
            if item["source_form"] == "wrapped":
                rows = wrapped(blob, item["locator"])
            else:
                data = archive[item["locator"]]
                if sha(data) != item["original_sha256"]:
                    raise ValueError(f"input identity mismatch: {name}")
                result[name + ".nec"] = data
                rows = records(data)
            free = serialize(rows, item["title"])
            if (
                fingerprint(rows) != item["records_sha256"]
                or free != (HERE / f"free/{name}.nec").read_bytes()
            ):
                raise ValueError(f"reconstruction mismatch: {name}")
    return result


def external(cache, fetch=False):
    """Read the verified Debian package as a data archive, without installation."""
    row = next(item for item in table("sources.tsv") if item["source"] == "xnec2c")
    deb = source(row, cache, fetch)
    data = subprocess.check_output(["dpkg-deb", "--fsys-tarfile", "-"], input=deb)
    prefix = "usr/share/doc/xnec2c/examples/"
    cases = table("external.tsv")
    names = {prefix + row["name"] + ".nec" for row in cases}
    names.update(prefix + "data/" + row["name"] + ".csv" for row in cases)
    archive = members(data, names)
    result = {}
    for item in cases:
        name = item["name"]
        deck = archive[prefix + name + ".nec"]
        csv = archive[prefix + "data/" + name + ".csv"]
        if sha(deck) != item["input_sha256"] or sha(csv) != item["csv_sha256"]:
            raise ValueError(f"external pair changed: {name}")
        rows = records(deck)
        gn = "|".join(str(int(r[1])) for r in rows if r[0] == "GN") or "-"
        if (
            fingerprint(rows) != item["records_sha256"]
            or gn != item["gn"]
            or sum(r[0] == "EX" for r in rows) != int(item["ex_count"])
            or sorted({r[0] for r in rows}) != item["cards"].split()
            or max(map(len, deck.splitlines())) != int(item["max_columns"])
        ):
            raise ValueError(f"external inventory changed: {name}")
        (fr,) = [r for r in rows if r[0] == "FR"]
        samples = csv.decode("ascii").splitlines()[1:]
        if len(samples) != fr[2] or len(samples) != int(item["csv_rows"]):
            raise ValueError(f"unexpected frequency count: {name}")
        for i, line in enumerate(samples):
            fields = line.split(",")
            expected = fr[5] + i * fr[6] if fr[1] == 0 else fr[5] * fr[6] ** i
            if len(fields) != 17 or not abs(float(fields[0]) - float(expected)) <= 1e-6:
                raise ValueError(f"unexpected CSV row: {name} at index {i}")
        result[name + ".nec"] = deck
        result[name + ".csv"] = csv
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=Path(".build/model-sources"))
    parser.add_argument("--fetch", action="store_true", help="download missing public files")
    parser.add_argument("--extract", type=Path, help="parent for new originals and external directories")
    parser.add_argument("--set", choices=["originals", "external", "all"], default="all")
    args = parser.parse_args()
    for load in (originals, external):
        if args.set in (load.__name__, "all"):
            files = load(args.cache, args.fetch)
            print(f"Verified {len(files)} data files in {load.__name__}")
            if args.extract is not None:
                target = args.extract / load.__name__
                target.mkdir(parents=True, exist_ok=False)
                for name, data in files.items():
                    (target / name).write_bytes(data)


if __name__ == "__main__":
    main()
