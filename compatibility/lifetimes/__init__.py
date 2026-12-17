"""Closed set of fixed-column network probes for the two historical builds."""

from pathlib import Path

HERE = Path(__file__).resolve().parent
EVIDENCE = HERE / "reference.jsonl"
GEOMETRY = (
    "CE NT+TL",
    "GW  1    7    0.0000        0.      -.25    0.0000        0.       .25      .001",
    "GW  2    7    0.3500        0.      -.25    0.3500        0.       .25      .001",
    "GE",
)
# Every excitation requests the relative admittance asymmetry (EX I4=10).
CONTROL = {
    "W50": "EX  1    1    1   10   50.0000   30.0000   10.0000",
    "W70": "EX  1    1    1   10   70.0000   30.0000   10.0000",
    "V1": "EX  0    1    4   10    1.0000",
    "V2": "EX  0    1    4   10    2.0000",
    "V11": "EX  0    2    4   10    1.0000",
    "NT": "NT  1    4    2    4    0.0200    0.0050   -0.0100   -0.0020    0.0150    0.0010",
    "TL": "TL  1    4    2    4   50.0000",
    "TX": "TL  1    4    2    4  -50.0000",
    "TE": "TL  0    4    0   11   50.0000    0.3500",
    "NT-": "NT  0   -1",
    "TL-": "TL  0   -1",
    "PT": "PT  0",
    "PQ": "PQ -1",
    "XQ": "XQ",
    "XQ1": "XQ  1",
    "RP": "RP  0    1    1    0   65.0000    0.0000",
    "FR": "FR  0    1            299.8000",
    "FR2": "FR  0    2            200.0000   50.0000",
}
CASES = {
    "wave": "W50 NT XQ1 TL W70 XQ FR XQ",
    "wave_nt": "W70 NT XQ",
    "wave_tl": "W70 TL XQ",
    "wave_both": "W70 NT TL XQ",
    "replace": "W50 NT XQ TL W70 XQ",
    "reload": "W50 NT XQ1 TL W70 NT TL XQ",
    "change_kind": "W50 NT XQ1 TL W70 XQ V1 XQ W70 XQ",
    "pending": "V1 NT XQ1 TL RP V2 XQ",
    "drive": "V1 NT TL XQ V2 XQ V11 XQ",
    "flags": "V1 NT PT PQ TL XQ",
    "cancel_nt": "V1 NT TL XQ NT- XQ",
    "cancel_tl": "V1 NT TL XQ TL- XQ",
    "unconnected": "V1 XQ",
    "stop": "V1 NT XQ1 TL- XQ",
    "clear": "V1 NT XQ TL- XQ",
    "sweep": "V1 NT TL FR2 XQ V1 XQ FR2 XQ",
    "mixed": "V1 NT TL RP",
    "explicit": "V1 NT TE XQ",
    "crossed": "V1 NT TX XQ",
    "reverse": "V1 TL NT XQ",
}


def deck(name):
    lines = [*GEOMETRY, *(CONTROL[token] for token in CASES[name].split()), "EN"]
    return ("\n".join(lines) + "\n").encode("ascii")
