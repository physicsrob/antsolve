"""Drive changes, network groups and cancellations on two parallel wires."""

GEOMETRY = (
    "CE NT+TL",
    "GW  1    7    0.0000        0.      -.25    0.0000        0.       .25      .001",
    "GW  2    7    0.3500        0.      -.25    0.3500        0.       .25      .001",
    "GE",
)
# Every excitation requests the relative admittance asymmetry (EX I4=10).
CONTROL = {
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
