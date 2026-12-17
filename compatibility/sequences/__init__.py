"""Closed set of order probes for the NEC2DX voltage-driven wire profile."""

from dataclasses import dataclass

# benchmarks/models/half.nec translated vertically by 0.5 m so both ends
# stay clear of the ground plane. GE controls connectivity independently of GN.
GEOMETRY = ("CE", "GW 1 21 0 0 .25 0 0 .75 .001", "GE 0")
CARDS = {
    "EX": "EX 0 1 11 0 1",
    "EX6": "EX 0 1 6 0 .5",
    "FR1": "FR 0 1 0 0 260",
    "FR2": "FR 0 2 0 0 210 40",
    "FRmul": "FR 1 3 0 0 200 1.2",
    "FRhold": "FR 0 2 0 0 260 0",
    "FRzero": "FR 0 0 0 0 260",
    "LD5": "LD 0 1 5 5 5",
    "LD15": "LD 0 1 15 15 10",
    "LDoff": "LD -1",
    "GN1": "GN 1",
    "GN0": "GN 0 0 0 0 13 .005",
    "GNoff": "GN -1",
    "EK": "EK",
    "EKoff": "EK -1",
    "KH": "KH 0 0 0 0 5",
    "PT": "PT 0 1 4 6",
    "PToff": "PT -1",
    "PTall": "PT -2",
    "PQ": "PQ 0 1 7 8",
    "PQoff": "PQ -1",
    "PQall": "PQ -2",
    "NE": "NE 0 2 1 1 .1 .1 .5 .02 0 0",
    "NH": "NH 0 1 2 1 .15 .2 .5 0 .02 0",
    "RP": "RP 0 3 2 0 30 15 45 60",
    "RP2": "RP 0 2 1 0 20 10 15 0",
    "XQ": "XQ",
    "XQ1": "XQ 1",
    "XQ2": "XQ 2",
    "XQ3": "XQ 3",
    "EN": "EN",
}


@dataclass(frozen=True)
class Probe:
    name: str
    sequence: str

    @property
    def controls(self):
        return tuple(CARDS[key] for key in self.sequence.split()) + ("EN",)

    @property
    def deck(self):
        return ("\n".join((*GEOMETRY, *self.controls)) + "\n").encode("ascii")


def probes():
    """Vary one control at a time, then exercise interactions across blocks."""
    for card in "EX6 FR1 EK EKoff KH GN1 GN0 GNoff LD5 LDoff PT PQ".split():
        yield Probe(f"restart_{card}", f"EX XQ {card} XQ RP")

    for card in "PT PQ XQ XQ1 XQ2 XQ3 RP NE NH FR1 EK KH GN1".split():
        yield Probe(f"source_{card}", f"EX {card} EX6 RP FR1 XQ")
        yield Probe(f"load_{card}", f"EX LD5 {card} LD15 RP FR1 XQ")

    for card in "PT PQ EX6 LD5 FR2 KH GNoff".split():
        yield Probe(f"replace_{card}", f"EX FR2 NE {card} NH XQ")
        yield Probe(f"defer_{card}", f"EX FR2 NE {card} XQ RP RP2")
        yield Probe(f"pattern_{card}", f"EX FR2 NE {card} RP XQ")

    for name, sequence in {
        "near_before_source": "FR2 NE EX RP",
        "two_warnings": "EX FR2 NH NE PT NH XQ RP",
        "second_execute": "EX FR2 NE EX6 XQ XQ RP",
        "pending_at_end": "EX FR2 NE EX6 XQ",
        "pending_after_solve": "EX XQ FR2 NE",
        "override_at_end": "EX FR2 NE FR1 XQ",
        "override_near": "EX FR2 NE FR1 NH RP",
        "override_pattern": "EX FR2 NE FR1 RP RP2",
        "carry_pattern": "EX FR2 NE FR1 RP FR2 NH XQ",
        "carry_cut": "EX FR2 NE FR1 XQ2 FR2 NH XQ",
        "overwritten_cut": "EX FR2 NE FR1 XQ2 RP2",
        "multi_cut": "EX FR2 NE EX6 XQ1 RP",
        "pending_sources": "EX XQ1 EX6 RP EK XQ",
        "pending_loads": "EX LD5 XQ1 LD15 EX6 XQ KH XQ",
        "kernel_headers": "EX XQ EK XQ KH XQ FR1 XQ EKoff XQ FR2 RP",
        "ground_switch": "EX RP GN1 RP GN0 RP GNoff RP",
        "load_switch": "EX LD5 PT LD15 XQ LD15 XQ LDoff XQ",
        "print_switch": "EX PT PQ XQ PToff PQall XQ RP EX6 XQ PTall PQoff KH XQ",
        "repeated_steps": "EX FRhold RP FRzero XQ FR1 XQ",
        "after_multiplication": "EX FRmul NH RP XQ NE RP2 EX6 XQ",
        "near_with_kernel": "EX EK NE RP",
        "near_over_ground": "EX GN1 NH RP",
    }.items():
        yield Probe(name, sequence)
