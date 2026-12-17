"""Run the candidate on the exact public inputs used by compatibility.models.replay."""

import argparse
from collections import Counter
import csv
from pathlib import Path
import json
import re
import shutil

from .models.corpus import table
from .models.observations import numeric_body
from .study import _sha, compare_pair, write_table


def pairs(replay, output, backend):
    build = json.loads((replay / "build.json").read_text("ascii"))
    with (replay / "runs.tsv").open() as stream:
        recorded = {(r["variant"], r["name"]): r for r in csv.DictReader(stream, delimiter="\t")}
    profiles = {
        "dx": "nec2dx",
        "dx-raw": "nec2dx",
        "free": "nec2d",
        "original": "nec2d",
        "sun4": "nec81",
    }
    for case in table("cases.tsv"):
        name = case["name"]
        for style, profile in profiles.items():
            form = {"dx": "free", "dx-raw": "original"}.get(style, style)
            digest = case[form + "_sha256"]
            if not digest:
                continue
            source = replay / style / name
            if (style, name) not in recorded:
                raise ValueError(
                    f"missing {style}/{name} in public replay, supply --cache to models.replay"
                )
            benchmark = recorded[style, name]
            if benchmark["input_sha256"] != digest:
                raise ValueError(f"recorded input changed for {source}")
            row = dict(
                profile=profile,
                family=style,
                name=name,
                source=case["source"],
                records_sha256=case["records_sha256"],
                input_sha256=digest,
                dialect="fixed81" if style == "sun4" else "free",
                backend=backend,
                reference="pending",
                candidate="not_run",
                identity="uncompared",
            )
            if style == "sun4" and benchmark["status"] == "guarded-network":
                row.update(reference="guarded", reference_note="Sun-4 network storage mismatch")
                yield row
                continue
            if style == "sun4" and benchmark["status"] == "nx-reopen":
                row.update(
                    reference="known_failure", reference_note="NX reopens output with STATUS=NEW"
                )
                yield row
                continue
            data = (source / "case.nec").read_bytes()
            if _sha(data) != digest:
                raise ValueError(f"stale public input {source}")
            text = (source / "case.out").read_text("ascii")
            status = (source / f"{profile}.status").read_text().strip()
            if (
                status != "0"
                or benchmark["status"] != "complete"
                or numeric_body(text) != benchmark["body_sha256"]
                or not re.search(r"(?m)^ \*+ DATA CARD NO\.\s*\d+\s+EN\s", text)
                or not re.search(r"(?m)^ RUN TIME =\s*\d+\.\d+\s*\Z", text)
            ):
                raise ValueError(f"incomplete reference run {source}")
            row["reference"] = "completed"
            row["reference_binary"] = build["executables"][profile]["sha256"]
            folder = output / profile / style / name
            folder.mkdir(parents=True, exist_ok=False)
            for file in ("case.nec", "case.out"):
                shutil.copyfile(source / file, folder / file)
            yield compare_pair(row, folder, data, text)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("replay", type=Path, help="fresh output of compatibility.models.replay")
    ap.add_argument("--out", type=Path, required=True, help="new directory for paired outputs")
    ap.add_argument("--backend", choices=("torch", "torch-op", "numpy"), default="torch")
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    rows = list(pairs(args.replay, args.out, args.backend))
    write_table(rows, args.out / "comparison.csv")
    for style in ("dx", "dx-raw", "free", "original", "sun4"):
        print(
            style,
            dict(
                Counter(
                    (r["reference"], r["candidate"], r["identity"])
                    for r in rows
                    if r["family"] == style
                )
            ),
        )
    if any(r["candidate"] == "error" or r["identity"] == "different" for r in rows):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
