"""Offline join of guide IDs, reconstructed print sites and saved native evidence."""

from collections import Counter, defaultdict
import csv
from hashlib import sha256
import io
import json
import re

from compatibility import printed
from . import HERE

ROOT = HERE.parent
PROFILES = ("nec", "nec2dx-bz", "nec2d", "nec2dx", "nec81")


def rows(name):
    with (ROOT / name).open(encoding="utf-8", newline="") as f:
        if name.endswith(".jsonl"):
            yield from map(json.loads, f)
        else:
            yield from csv.DictReader(f, delimiter="," if name.endswith(".csv") else "\t")


def source(printed_dir):
    if printed_dir is None:
        return None
    data = (printed_dir / "transcription" / "nec.f").read_bytes()
    if sha256(data).hexdigest() != printed.SOURCES["nec"]:
        raise ValueError("unreviewed Part II transcription")
    lines = data.decode("ascii").splitlines()
    if [i for i, line in enumerate(lines, 1) if re.search(r"\b777\b", line)] != [984]:
        raise ValueError("unexpected EOF flag reference")
    return lines


def sites(guide, notes, lines=None):
    """Use the Part II margin addresses. BLCKIN is an ENTRY in BLCKOT."""
    addresses = {
        i: (block, n)
        for block in printed.blocks()
        if block.row <= printed.SPLIT
        for i, n in block.addresses()
    }
    seen = set()
    for g, r in zip(guide, notes, strict=True):
        if g["number"] != r["id"] or g["disposition"] not in ("verify", r["effect"]):
            raise ValueError("guide and review disagree")
        for span in r["context_rows"].split():
            a, *b = map(int, span.split("-"))
            if not 1 <= a <= (b[0] if b else a) < printed.SPLIT:
                raise ValueError("invalid source range")
        references = []
        for i in map(int, r["print_rows"].split()):
            b, n = addresses[i]
            routine = {"NEC": "MAIN", "BLCKOT": "BLCKIN"}.get(b.routine, b.routine)
            if routine not in g["routine"].split("/") or i in seen:
                raise ValueError(f"unexpected print site {i}")
            seen.add(i)
            references.append(f"{b.tag}{n}@{b.page}")
            if lines is not None:
                if not re.search(r"\bPRINT \d+", lines[i - 1]):
                    raise ValueError(f"missing PRINT at {i}")
                # Unknown geometry also prints the offending card before STOP.
                follow = lines[i + (i == 2479)].strip()
                effect = (
                    "conditional"
                    if follow == "IF (NEOF.NE.777) STOP"
                    else "stop" if follow == "STOP" else "continue"
                )
                if effect != r["effect"]:
                    raise ValueError(f"changed branch at {i}")
        yield dict(g, **r, sites=" ".join(references))


def observations():
    """One row per contributing run. Count repeated warnings in a trace separately."""

    def event(number, action, program, name, channel=None, count=1):
        if action == "guard":
            channel = "-"
        elif channel is None:
            channel = "stdout" if program == "nec" else "listing"
        return dict(
            id=str(number),
            action=action,
            program=program,
            case=name,
            channel=channel,
            count=count,
            path=path,
            line=i,
        )

    path = "contracts/probes.tsv"
    for i, r in enumerate(rows(path), 2):
        key = r["diagnostic"]
        if key == "-":
            continue
        if not key.isdigit():
            if key not in ("eof", "grid-open", "file-open"):
                raise ValueError("new host failure")
            yield event(key, "io", r["profile"], r["case"], r["channel"])
            continue
        if r["status"] != "0" or r["outcome"] not in ("early", "complete"):
            raise ValueError("unclassified numbered diagnostic")
        action = "continue" if r["outcome"] == "complete" else "stop"
        yield event(key, action, r["profile"], r["case"], r["channel"])
    path = "joins/results.tsv"
    for i, r in enumerate(rows(path), 2):
        key = r["outcome"].split("/")[0]
        if key in ("geometry", "solved"):
            continue
        for p in ("nec", "nec2dx-bz"):
            yield event({"connection": 2, "below": 21, "in_plane": 22}[key], "stop", p, r["case"])
    for path, label, key in (
        ("changes/results.tsv", "missing_tag", 27),
        ("impedance/results.tsv", "unknown_label", 18),
    ):
        for i, r in enumerate(rows(path), 2):
            if r["outcome"] == label:
                yield event(key, "stop", r["program"], r["case"])
    path = "lifetimes/reference.jsonl"
    for i, r in enumerate(rows(path), 1):
        if r["outcome"] == "ordinal_stop":
            if r["events"][-1]["event"] != "ordinal_stop":
                raise ValueError("lost terminal stop")
            yield event(1, "stop", r["program"], r["case"])
    path = "sequences/reference.jsonl"
    items = rows(path)
    program = next(items)["solver"]
    for i, r in enumerate(items, 2):
        n = sum(e[1] == "replace" for e in r["events"])
        if n:
            yield event(46, "continue", program, r["name"], count=n)
    path = "limits/results.tsv"
    for i, r in enumerate(rows(path), 2):
        if r["truncation"] == "1":
            if (r["ordinary"], r["normalized"]) != ("201", "200"):
                raise ValueError("new truncation")
            yield event(37, "continue", r["program"], r["case"])
        if r["outcome"] == "guarded":
            if r["case"] != "sweep41_1" or r["sent_sha256"] != "-":
                raise ValueError("new guard")
            yield event(42, "guard", r["program"], r["case"])
    path = "diagnostics/controls.tsv"
    for i, r in enumerate(rows(path), 2):
        if r["diagnostic"] != "-":
            action = {"stop": "stop", "solved": "continue"}[r["outcome"]]
            yield event(r["diagnostic"], action, r["program"], r["case"])
    # A paired preflight skipped both references. Count each excluded input once.
    path = "historical/results.csv"
    for i, r in enumerate(rows(path), 2):
        if r["path"] == "guarded" and "segments outside 1..300" in r["reason"]:
            yield event(33, "guard", "paired", r["case"])
    path = "surfaces/index.tsv"
    for i, r in enumerate(rows(path), 2):
        if r["study"] == "guarded" and "segments exceed 300" in r["reason"]:
            yield event(33, "guard", "paired", r["name"])


def combine(events, lines=None):
    grouped = defaultdict(list)
    for e in events:
        if e["action"] != "io":
            grouped[e["id"]].append(e)
    records = list(sites(rows("contracts/diagnostics.tsv"), rows("diagnostics/review.tsv"), lines))
    if [r["id"] for r in records] != list(map(str, range(1, 47))):
        raise ValueError("diagnostic inventory changed")
    index = []
    for r in records:
        counts = Counter()
        keys = []
        for e in grouped.pop(r["id"], []):
            if e["action"] == "guard":
                counts["guard"] += 1
            else:
                if (
                    e["action"] != r["effect"]
                    or e["program"] not in PROFILES
                    or e["channel"] not in ("stdout", "listing")
                ):
                    raise ValueError(f"review unexpected diagnostic {e}")
                counts[e["program"]] += e["count"]
            key = e["path"].split("/")[0] + "/" + e["case"]
            if key not in keys:
                keys.append(key)
        scope = (
            "historical"
            if counts["nec"]
            else "ports" if any(counts[k] for k in PROFILES) else "unseen"
        )
        index.append(
            dict(
                id=r["id"],
                routine=r["routine"],
                guide_page=r["guide_page"],
                guide=r["disposition"],
                effect=r["effect"],
                print_sites=r["sites"],
                observed=scope,
                **{k: counts[k] for k in PROFILES},
                guards=counts["guard"],
                cases=" ".join(keys) or "-",
            )
        )
    if grouped:
        raise ValueError("unknown diagnostic ID")
    return index


def render(records):
    f = io.StringIO()
    writer = csv.DictWriter(f, list(records[0]), delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
    return f.getvalue().encode("ascii")
