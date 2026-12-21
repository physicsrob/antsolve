"""Inventory one trusted local wheel and sdist without importing their code."""

import argparse
from collections import Counter
from email.parser import BytesHeaderParser
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import re
import subprocess
import tarfile
import zipfile


NOTICES = re.compile(
    r"^(licen[cs]e|copying|copyright|notice|authors|credits|third[-_]?party)", re.I
)


def wheel_files(path):
    with zipfile.ZipFile(path) as z:
        entries = [entry for entry in z.infolist() if not entry.is_dir()]
        files = {entry.filename: z.read(entry) for entry in entries}
    if len(files) != len(entries):
        raise ValueError("duplicate wheel entries")
    return files


def sdist_files(path):
    with tarfile.open(path) as t:
        entries = [entry for entry in t if not entry.isdir()]
        if not all(entry.isfile() for entry in entries):
            raise ValueError("non-regular sdist entry")
        root = path.name.removesuffix(".tar.gz") + "/"
        if not all(entry.name.startswith(root) for entry in entries):
            raise ValueError("unexpected sdist root")
        files = {
            entry.name[len(root) :]: t.extractfile(entry).read() for entry in entries
        }
    if len(files) != len(entries):
        raise ValueError("duplicate sdist entries")
    return files


def describe(path, files, metadata):
    headers = BytesHeaderParser().parsebytes(files[metadata])
    return {
        "archive": path.name,
        "sha256": sha256(path.read_bytes()).hexdigest(),
        "members": len(files),
        "file_types": dict(
            Counter(Path(name).suffix or "(no extension)" for name in files)
        ),
        "metadata": {
            key: headers.get_all(key, [])
            for key in (
                "Metadata-Version",
                "Name",
                "Version",
                "Requires-Dist",
                "License",
                "License-Expression",
                "License-File",
            )
        },
        "notice_names": sorted(
            name for name in files if NOTICES.match(Path(name).name)
        ),
    }


def revision_diff(revision, files):
    """Compare raw member bytes against the requested Git tree, without checking it out."""
    names = subprocess.check_output(
        ["git", "ls-tree", "-r", "--name-only", "-z", revision]
    )
    tracked = set(names.decode().split("\0"))
    shared = sorted(tracked.intersection(files))
    query = "".join(f"{revision}:{name}\n" for name in shared)
    result = subprocess.run(
        ["git", "cat-file", "--batch"],
        input=query.encode(),
        stdout=subprocess.PIPE,
        check=True,
    )
    stream = BytesIO(result.stdout)
    different = []
    for name in shared:
        length = int(stream.readline().split()[-1])
        if files[name] != stream.read(length):
            different.append(name)
        if stream.read(1) != b"\n":
            raise ValueError("unexpected Git object boundary")
    return {
        "revision": subprocess.check_output(
            ["git", "rev-parse", revision], text=True
        ).strip(),
        "tracked_members": len(shared),
        "untracked_members": sorted(set(files) - tracked),
        "different_bytes": different,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument(
        "--revision", help="optional Git tree to compare with the sdist"
    )
    args = parser.parse_args()
    (wheel,) = args.directory.glob("nec_neo-*.whl")
    (sdist,) = args.directory.glob("nec_neo-*.tar.gz")
    w = wheel_files(wheel)
    s = sdist_files(sdist)
    (metadata,) = (name for name in w if name.endswith(".dist-info/METADATA"))
    result = {
        "wheel": describe(wheel, w, metadata),
        "sdist": describe(sdist, s, "PKG-INFO"),
    }
    if args.revision:
        result["source_comparison"] = revision_diff(args.revision, s)
    rows = ["member\tarchive\tbytes\tsha256"]
    for name in sorted(w.keys() | s.keys()):
        if name in w and name in s:
            if w[name] != s[name]:
                raise ValueError(f"wheel and sdist disagree on {name}")
            where = "both"
        else:
            where = "wheel" if name in w else "sdist"
            if name.startswith("necneo/"):
                raise ValueError(f"package member in {where} alone: {name}")
        data = w[name] if name in w else s[name]
        rows.append(f"{name}\t{where}\t{len(data)}\t{sha256(data).hexdigest()}")
    result["package_members"] = sum(name.startswith("necneo/") for name in w)
    args.output.mkdir(exist_ok=True, parents=True)
    (args.output / "files.tsv").write_text("\n".join(rows) + "\n", encoding="utf-8")
    (args.output / "inventory.json").write_text(
        json.dumps(result, sort_keys=True, indent=2) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
