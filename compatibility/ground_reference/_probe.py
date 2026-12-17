"""Isolated subprocess for one run of a hash-checked third-party NEC-81 port."""

import json
from pathlib import Path
import sys


def november(height, gn):
    from nec81.intrp import intrp
    from nec81.main2 import gwave
    from nec81.nec81 import main
    from nec81.somnec.tests.sweepGn0Gn2 import buildNec81Deck, parseReport

    deck = buildNec81Deck(int(gn), float(height) * (299.792458 / 7.15))
    Path("case.nec").write_bytes(deck.encode("ascii"))
    counts = dict(intrp=0, within_0p2=0, used_first_grid=0, gwave=0)

    def observe(frame, event, value):
        if event != "return":
            return
        if frame.f_code is intrp.__code__:
            local = frame.f_locals
            counts["intrp"] += 1
            counts["within_0p2"] += int(local["x"] <= local["state"].xsa[1])
            counts["used_first_grid"] += int(local["c"]["igrs"] == 1)
        elif frame.f_code is gwave.__code__:
            counts["gwave"] += 1

    sys.setprofile(observe)
    try:
        main(["case.nec", "nov.out", "--no-plots3d"])
    finally:
        sys.setprofile(None)
    z, gain = parseReport("nov.out")
    return dict(values=[z.real, z.imag, gain], **counts)


def december(mode, grid=None):
    from nec81.mainsa import runNec
    from nec81.necState import NECState

    state = NECState()
    state.apiRecords = []
    with open("case.nec") as deck, open(mode + ".out", "w") as report:
        runNec(inputStream=deck, outputStream=report, state=state, somnecPath=grid)
    (record,) = state.apiRecords
    pattern = record["pattern"]
    if len(pattern) != 19 or tuple(pattern[0, :2]) != (0, 0):
        raise ValueError("expected the published cut starting at zenith")
    z = record["zped"]
    return dict(values=[z.real, z.imag, float(pattern[0, 2])])


if __name__ == "__main__":
    mode, package, *params = sys.argv[1:]
    sys.path.insert(0, package)
    result = november(*params) if mode == "nov" else december(mode, *params)
    Path(mode + ".json").write_text(json.dumps(result, allow_nan=False))
