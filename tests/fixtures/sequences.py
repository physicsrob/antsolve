"""Short command sequences for comparing reuse with fresh factorizations."""

GEOMETRY = ("CE", "GW 1 21 0 0 .25 0 0 .75 .001", "GE 0")
CARDS = {
    "EX": "EX 0 1 11 0 1",
    "EX6": "EX 0 1 6 0 .5",
    "FR1": "FR 0 1 0 0 260",
    "FR2": "FR 0 2 0 0 210 40",
    "FRhold": "FR 0 2 0 0 260 0",
    "FRzero": "FR 0 0 0 0 260",
    "LD5": "LD 0 1 5 5 5",
    "LD15": "LD 0 1 15 15 10",
    "LDoff": "LD -1",
    "GN1": "GN 1",
    "GN0": "GN 0 0 0 0 13 .005",
    "GNoff": "GN -1",
    "EK": "EK",
    "KH": "KH 0 0 0 0 5",
    "PT": "PT 0 1 4 6",
    "NE": "NE 0 2 1 1 .1 .1 .5 .02 0 0",
    "NH": "NH 0 1 2 1 .15 .2 .5 0 .02 0",
    "RP": "RP 0 3 2 0 30 15 45 60",
    "RP2": "RP 0 2 1 0 20 10 15 0",
    "XQ": "XQ",
    "XQ1": "XQ 1",
}
SEQUENCES = {
    "restart_EX6": "EX XQ EX6 XQ RP",
    "source_RP": "EX RP EX6 RP FR1 XQ",
    "load_EK": "EX LD5 EK LD15 RP FR1 XQ",
    "load_KH": "EX LD5 KH LD15 RP FR1 XQ",
    "load_GN1": "EX LD5 GN1 LD15 RP FR1 XQ",
    "defer_EX6": "EX FR2 NE EX6 XQ RP RP2",
    "replace_GNoff": "EX FR2 NE GNoff NH XQ",
    "carry_pattern": "EX FR2 NE FR1 RP FR2 NH XQ",
    "pending_loads": "EX LD5 XQ1 LD15 EX6 XQ KH XQ",
    "ground_switch": "EX RP GN1 RP GN0 RP GNoff RP",
    "load_switch": "EX LD5 PT LD15 XQ LD15 XQ LDoff XQ",
    "repeated_steps": "EX FRhold RP FRzero XQ FR1 XQ",
    "near_with_kernel": "EX EK NE RP",
    "near_over_ground": "EX GN1 NH RP",
}


def decks():
    for name, sequence in SEQUENCES.items():
        controls = (CARDS[key] for key in sequence.split())
        yield name, "\n".join((*GEOMETRY, *controls, "EN", "")).encode("ascii")
