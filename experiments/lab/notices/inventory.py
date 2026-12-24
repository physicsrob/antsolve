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
        files = {entry.name[len(root) :]: t.extractfile(entry).read() for entry in entries}
    if len(files) != len(entries):
        raise ValueError("duplicate sdist entries")
    return files


def describe(path, files, metadata):
    headers = BytesHeaderParser().parsebytes(files[metadata])
    return {
        "archive": path.name,
        "sha256": sha256(path.read_bytes()).hexdigest(),
        "members": len(files),
        "file_types": dict(Counter(Path(name).suffix or "(no extension)" for name in files)),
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
        "notice_names": sorted(name for name in files if NOTICES.match(Path(name).name)),
    }


def verify_revision_inputs(tracked, files):
    """A local deletion can make a glob miss the same file in both archives."""
    required = {
        name
        for name in tracked
        if name == "CITATION.cff"
        or name.startswith(("antsolve/", "licenses/"))
        or re.fullmatch(r"docs/[^/]+\.md|examples/[^/]+\.(py|md)", name)
        or ("/" not in name and NOTICES.match(name))
    }
    if missing := required - files.keys():
        raise ValueError(f"tracked release inputs missing from source archive: {sorted(missing)}")


def revision_diff(revision, files, *, check=False):
    """Compare raw member bytes against the requested Git tree, without checking it out."""
    names = subprocess.check_output(["git", "ls-tree", "-r", "--name-only", "-z", revision])
    tracked = set(names.decode().split("\0"))
    if check:
        verify_revision_inputs(tracked, files)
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
        "revision": subprocess.check_output(["git", "rev-parse", revision], text=True).strip(),
        "tracked_members": len(shared),
        "untracked_members": sorted(set(files) - tracked),
        "different_bytes": different,
    }


def check_pair(wheel, result):
    """Compare the package bytes and terms to the checkout, sidecar and Git tree."""
    from experiments.lab.release.check import verify_pair
    from tests.check_release import GENERATED

    checked = verify_pair(wheel)
    for key in ("wheel", "sdist"):
        if checked[key + "_sha256"] != result[key]["sha256"]:
            raise ValueError(f"{key} changed during inventory")
    source = result["source_comparison"]
    if source["different_bytes"]:
        raise ValueError(f"members differ from Git: {source['different_bytes']}")
    if set(source["untracked_members"]) != GENERATED:
        raise ValueError(f"unexpected generated members: {source['untracked_members']}")
    if result["wheel"]["metadata"] != result["sdist"]["metadata"]:
        raise ValueError("wheel and source metadata disagree")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--revision", help="optional Git tree to compare with the sdist")
    parser.add_argument(
        "--check",
        action="store_true",
        help="verify both packages, notices and checksums against this checkout and --revision (default HEAD). Use python -m experiments.lab.notices.inventory",
    )
    args = parser.parse_args()
    (wheel,) = args.directory.glob("antsolve-*.whl")
    (sdist,) = args.directory.glob("antsolve-*.tar.gz")
    w = wheel_files(wheel)
    s = sdist_files(sdist)
    (metadata,) = (name for name in w if name.endswith(".dist-info/METADATA"))
    result = {
        "wheel": describe(wheel, w, metadata),
        "sdist": describe(sdist, s, "PKG-INFO"),
    }
    if args.revision or args.check:
        result["source_comparison"] = revision_diff(args.revision or "HEAD", s, check=args.check)
    rows = ["member\tarchive\tbytes\tsha256"]
    for name in sorted(w.keys() | s.keys()):
        if name in w and name in s:
            if w[name] != s[name]:
                raise ValueError(f"wheel and sdist disagree on {name}")
            where = "both"
        else:
            where = "wheel" if name in w else "sdist"
            if name.startswith("antsolve/"):
                raise ValueError(f"package member in {where} alone: {name}")
        data = w[name] if name in w else s[name]
        rows.append(f"{name}\t{where}\t{len(data)}\t{sha256(data).hexdigest()}")
    result["package_members"] = sum(name.startswith("antsolve/") for name in w)
    if args.check:
        check_pair(wheel, result)
    args.output.mkdir(exist_ok=True, parents=True)
    (args.output / "files.tsv").write_text("\n".join(rows) + "\n", encoding="utf-8")
    (args.output / "inventory.json").write_text(
        json.dumps(result, sort_keys=True, indent=2) + "\n", encoding="utf-8"
    )
    if args.check:
        metadata = result["wheel"]["metadata"]
        expression = metadata["License-Expression"] or ["undeclared"]
        print(
            f"Verified {result['package_members']} package files and {len(s)} source members. "
            f"License expression {expression[0]}, {len(metadata['License-File'])} notice files."
        )


if __name__ == "__main__":
    main()
