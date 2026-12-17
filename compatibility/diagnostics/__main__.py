"""Audit saved diagnostic sightings. Optionally check the Part II print branches."""

import argparse
from collections import Counter
from pathlib import Path

from . import HERE
from .audit import combine, observations, render, rows, source


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--printed", type=Path, help="Trusted build containing transcription/nec.f")
    parser.add_argument("--output", type=Path, help="New directory for index and event locations")
    parser.add_argument("--show", type=int, choices=range(1, 47), metavar="ID")
    parser.add_argument("--check", action="store_true")
    a = parser.parse_args()
    events = list(observations())
    index = combine(events, source(a.printed))
    raw = render(index)
    if a.output:
        a.output.mkdir(parents=True)
        (a.output / "index.tsv").write_bytes(raw)
        (a.output / "events.tsv").write_bytes(render(events))
    if a.check and raw != (HERE / "index.tsv").read_bytes():
        raise ValueError("index changed")
    if a.show:
        r = index[a.show - 1]
        g = list(rows("contracts/diagnostics.tsv"))[a.show - 1]
        note = list(rows("diagnostics/review.tsv"))[a.show - 1]
        print(r["id"], g["condition"], f'(Part III p. {g["guide_page"]})')
        print(r["effect"], r["print_sites"], r["observed"])
        print(note["listing_finding"])
        print(note["next_check"])
        for e in events:
            if e["id"] == r["id"]:
                print(
                    e["program"],
                    e["case"],
                    e["action"],
                    e["channel"],
                    e["count"],
                    f'{e["path"]} line {e["line"]}',
                )
    else:
        print("Part II", "transcription verified" if a.printed else "margin index only")
        print("Source dispositions", dict(Counter(r["effect"] for r in index)))
        print("Runtime evidence by ID", dict(Counter(r["observed"] for r in index)))
        print("Unseen", *(r["id"] for r in index if r["observed"] == "unseen"))
        print("Matched runs", dict(Counter(e["action"] for e in events)))


if __name__ == "__main__":
    main()
