"""Check the preserved observations and summarize the preselected response measures."""

import math
from collections import Counter
from statistics import mean

from .compare import BLOCK, BOX, CHANGED, LOOP, ROD, TANK, comparison, read

# Each laboratory observation gets at most one vote within each measure.
# The two box records differ only in which NEC-5 trace was transcribed.
GROUPS = (
    ("Coated loop (mS)", LOOP, {"G", "B"}, 5),
    ("Closed loop with block, shift (percentage points)", BLOCK, {"Resonance shift"}, 2),
    ("Image resistance over the square (ohms)", ROD, {"Image resistance"}, 12),
    ("Box (mS)", BOX, {"Feed admittance"}, 16),
    ("Liquid impedance (ohms)", TANK, {"Feed impedance"}, 6),
    ("Liquid change (ohms)", TANK, {"Liquid substitution"}, 3),
)
COLUMNS = ("nec2", "opennec", "previous_default", "default")


def phasor(row, name):
    return complex(float(row[f"{name}_re"]), float(row[f"{name}_im"] or 0))


def audit(rows):
    original = read("expanded/comparisons.csv")
    counts = Counter()
    for a, b in zip(original, rows, strict=True):
        for k, v in a.items():
            changed = k.startswith("default_")
            if b["previous_" + k if changed else k] != v:
                raise ValueError(f"archived column {k} changed for {a['case']}")
        if a["source"] in CHANGED:
            counts[a["source"]] += 1
            if a["default_model"] == b["default_model"]:
                raise ValueError(f"model not identified for {a['case']}")
        elif any(b[k] != v for k, v in a.items()):
            raise ValueError(f"outside the planned comparison for {a['case']}")
        if not b["default_re"]:
            raise ValueError(f"absent updated Antsolve prediction at {a['case']}")
        err = abs(phasor(b, "default") - phasor(b, "measured"))
        if not math.isfinite(err) or abs(float(b["default_abs_difference"]) - err) > 1e-6:
            raise ValueError(f"incorrect prediction error for {a['case']}")
    if counts != CHANGED:
        raise ValueError(f"changed cases {counts}")


def summaries(rows):
    for label, source, quantities, count in GROUPS:
        sample = [
            r
            for r in rows
            if r["source"] == source
            and r["quantity"] in quantities
            and (source != BOX or r["published_model"] == "NEC-5 model 1")
        ]
        if len(sample) != count or len({(r["quantity"], r["case"]) for r in sample}) != count:
            raise ValueError(f"{label} requires {count} distinct observations")

        def error(column):
            if any(not r[column + "_re"] for r in sample):
                return None
            return mean(abs(phasor(r, column) - phasor(r, "measured")) for r in sample)

        yield label, count, tuple(map(error, COLUMNS))


def main():
    rows = comparison()
    audit(rows)
    print("Absolute errors in order", *COLUMNS)
    for label, n, scores in summaries(rows):
        print(label, n, *("—" if x is None else f"{x:.5f}" for x in scores))
    print("NEC-2 omits the jacket. Both NEC-2 and OpenNEC omit finite dielectric blocks.")


if __name__ == "__main__":
    main()
