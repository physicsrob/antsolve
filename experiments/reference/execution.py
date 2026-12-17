"""Trace the PyNEC library's action boundaries under repeated card requests."""

import csv

from .engine import prepare
from .models import RESULTS, dipole
from .probe import Probe


def trace():
    p = Probe()
    for study, sequence in {
        "successive": "XQ RP RP XQ EX XQ LD XQ FR XQ",
        "pattern_first": "RP XQ EX RP RP",
        "sweep": "FR NE XQ RP",
        "single_near": "NE XQ RP",
    }.items():
        p.start(False)
        c = prepare(p.api, dipole())
        calls = {
            "XQ": (c.xq_card, (0,)),
            "EX": (c.ex_card, (0, 1, 5, 0, 1, 0, 0, 0, 0, 0)),
            "RP": (c.rp_card, (0, 5, 1, 0, 0, 0, 0, 0, 0, 45, 0, 0, 0)),
            "FR": (c.fr_card, (0, 3, 200, 50)),
            "LD": (c.ld_card, (0, 1, 5, 5, 10, 0, 0)),
            "NE": (c.ne_card, (0, 1, 1, 1, 0.1, 0, 0, 0, 0, 0)),
        }
        for j, key in enumerate(sequence.split()):
            fn, args = calls[key]
            fn(*args)
            yield dict(
                study=study,
                step=j + 1,
                card=key,
                **{
                    k: p.profile()[k + "_calls"]
                    for k in ["assembly", "factor", "backsolve", "pattern"]
                },
            )


if __name__ == "__main__":
    with open(RESULTS / "execution.csv", "w") as f:
        for i, row in enumerate(trace()):
            if i == 0:
                w = csv.DictWriter(f, row.keys())
                w.writeheader()
            w.writerow(row)


def frequency_results():
    import PyNEC

    for sequence in ["FR RP", "FR XQ RP", "FR XQ FR RP", "FR NE XQ RP"]:
        c = prepare(PyNEC, dipole())
        for name in sequence.split():
            if name == "FR":
                c.fr_card(0, 3, 200, 50)
            elif name == "NE":
                c.ne_card(0, 1, 1, 1, 0.1, 0, 0, 0, 0, 0)
            elif name == "XQ":
                c.xq_card(0)
            elif name == "RP":
                c.rp_card(0, 5, 1, 0, 0, 0, 0, 0, 0, 45, 0, 0, 0)
        for i in range(3):
            rp = c.get_radiation_pattern(i)
            yield dict(
                sequence=sequence,
                index=i,
                frequency_mhz=rp.get_frequency() / 1e6,
                broadside_db=rp.get_gain()[2, 0],
            )


if __name__ == "__main__":
    with open(RESULTS / "frequency_order.csv", "w") as f:
        for i, row in enumerate(frequency_results()):
            if i == 0:
                w = csv.DictWriter(f, row.keys())
                w.writeheader()
            w.writerow(row)
