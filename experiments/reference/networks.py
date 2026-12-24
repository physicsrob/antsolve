"""Exercise the terminal formulation on explicit network and line cards.

The log-periodic array follows Burke and Poggio's NEC-2 User's Guide,
example 5. https://nec2.org/part_3/examples/ex5.html

The fixtures have a single contiguous network group between FR and EX.
Ground, geometry and frequency are supplied by the single-job grammar.
"""

import csv
from dataclasses import replace

import numpy as np

from ..deck_credits import benchmark
from ..tensor.terminals import Terminals, line_admittance
from ..tensor.wire import ETA
from .deck import fields, fixed, free_records, parse
from .engine import normrel
from .models import MODELS, RESULTS, corpus, log_periodic_model

BASE = MODELS.parent / "networks"


def cases():
    ex5 = log_periodic_model()
    centers = [w.n // 2 + 1 for w in ex5.wires]
    cards = tuple(
        (
            "TL",
            i,
            centers[i - 1],
            i + 1,
            centers[i],
            -50.0,
            0.0,
            0.0,
            0.0,
            0.02 if i == 11 else 0.0,
            0.0,
        )
        for i in range(1, 12)
    )
    yield "manual5", ex5, cards
    pair = replace(dict(corpus())["pair"], sources=((1, 11, 1.0),))
    for z, name in [(50.0, "direct"), (-50.0, "crossed")]:
        yield name, pair, (("TL", 1, 11, 2, 11, z, 0.0, 0.0, 0.0, 0.0, 0.0),)
    yield "shunts", pair, (("TL", 1, 11, 2, 11, 75.0, 0.3, 0.001, 0.002, 0.02, -0.003),)
    # Symmetric passive network. A 100 ohm connection in parallel with
    # susceptance and shunts on the two terminal pairs.
    nt = (("NT", 1, 11, 2, 11, 0.012, 0.006, -0.01, -0.005, 0.016, 0.003),)
    yield "admittance", pair, nt
    soil = replace(
        pair,
        ground=0,
        wires=tuple(replace(w, a=(w.a[0], 0, 0.08), b=(w.b[0], 0, 0.58)) for w in pair.wires),
    )
    yield "above_soil", soil, nt


def serialize(name, model, cards, style):
    records = list(model.cards())
    i = next(i for i, card in enumerate(records) if card[0] == "EX")
    records[i:i] = cards
    lines = free_records(records) if style == "free" else map(fixed, records)
    return benchmark(name) + f"CM Network test {name}\nCE\n" + "".join(row + "\n" for row in lines)


def read(text, style):
    ordinary = []
    cards = []
    previous = None
    for row in text.splitlines():
        if row[:2] in ("NT", "TL"):
            if len(row) > 80 or previous not in ("FR", "TL", "NT"):
                raise ValueError("Unexpected network record")
            kind, i, f = fields(row, style, extra=("NT", "TL"))
            if min(i) < 1 or not np.isfinite(f).all():
                raise ValueError("Only positive network tags and local numbers")
            cards.append((kind, *i, *f))
        else:
            if previous in ("NT", "TL") and row[:2] != "EX":
                raise ValueError("Expected source after network cards")
            ordinary.append(row)
        previous = row[:2]
    if not cards:
        raise ValueError("Expected at least one network card")
    return parse("\n".join(ordinary), style), cards


def topology(model, cards):
    tags = np.repeat([w.tag for w in model.wires], [w.n for w in model.wires])
    segments = []

    def index(tag, n):
        group = np.flatnonzero(tags == tag)
        if not 1 <= n <= len(group):
            raise ValueError("Invalid network reference")
        element = int(group[n - 1])
        if element not in segments:
            segments.append(element)
        return segments.index(element)

    drive = []
    for tag, n, v in model.sources:
        if index(tag, n) != len(drive):
            raise ValueError("Duplicate voltage source")
        drive.append(v)
    edges = []
    for key, a, na, b, nb, *params in cards:
        i, j = index(a, na), index(b, nb)
        if i == j:
            raise ValueError("Coincident network terminals")
        edges.append((key, i, j, params))
    return segments, drive, edges


def setup(model, cards):
    segments, drive, edges = topology(model, cards)
    terminals = Terminals(model, segments)
    wavelength = terminals.geometry.wavelength
    pos = terminals.geometry.center[segments]
    circuit = np.zeros_like(terminals.admittance)
    for key, i, j, f in edges:
        if key == "TL":
            distance = np.linalg.norm(pos[i] - pos[j]) if f[1] == 0 else f[1] / wavelength
            y = line_admittance(f[0], distance, complex(*f[2:4]), complex(*f[4:6]))
        elif key == "NT":
            x, m, z = (complex(*f[k : k + 2]) for k in (0, 2, 4))
            y = np.array([[x, m], [m, z]])
        else:
            raise ValueError(key)
        circuit[np.ix_([i, j], [i, j])] += y
    return terminals, np.array(drive), circuit


def reference(model, cards):
    import PyNEC

    from .engine import prepare

    c = prepare(PyNEC, replace(model, sources=()))
    for kind, *value in cards:
        (c.tl_card if kind == "TL" else c.nt_card)(*value)
    for tag, local, v in model.sources:
        c.ex_card(0, tag, local, 0, v.real, v.imag, 0, 0, 0, 0)
    nt = 61 if model.ground == -1 else 31
    c.rp_card(0, nt, 60, 0, 0, 0, 0, 0.0, 0.0, 3.0, 6.0, 0.0, 0.0)
    port = c.get_input_parameters(0)
    pattern = c.get_radiation_pattern(0)
    return (
        port.get_impedance().copy(),
        port.get_power().sum(),
        c.get_structure_currents(0).get_current().copy(),
        np.array([pattern.get_e_theta(), pattern.get_e_phi()]).reshape(2, -1),
        pattern.get_gain().T.ravel().copy(),
    )


def evaluate(name, text, style):
    job, cards = read(text, style)
    ports, drive, net = setup(job, cards)
    solution = ports.solve(drive, net)
    z, power, current, field, gain = reference(job, cards)
    nt = 61 if job.ground == -1 else 31
    th = np.deg2rad(np.tile(np.arange(nt) * 3, 60))
    ph = np.deg2rad(np.repeat(np.arange(60) * 6, nt))
    calc = np.array(ports.plan.field(ports.geometry, solution.abc, th, ph))
    total = np.sum(abs(calc) ** 2, axis=0)
    predict = 10 * np.log10(np.maximum(1e-100, 2 * np.pi * total / (ETA * solution.input_power)))
    keep = gain > gain.max() - 60
    wire = solution.abc[0] + solution.abc[2]
    zout = drive / solution.source_current
    loss = solution.circuit_power
    return dict(
        name=name,
        style=style,
        n=job.n,
        terminals=len(ports.segments),
        networks=len(cards),
        ref_R=z[0].real,
        ref_X=z[0].imag,
        R=zout[0].real,
        X=zout[0].imag,
        input_W=power,
        antenna_W=solution.antenna_power,
        circuit_W=loss,
        peak_dBi=gain.max(),
        wire_I_A=abs(wire[ports.segments[0]]),
        drive_I_A=abs(solution.source_current[0]),
        port_rel=normrel(zout, z),
        input_rel=abs(solution.input_power / power - 1),
        current_rel=normrel(wire, current),
        field_rel=normrel(calc, field),
        gain_max_db=max(abs(gain[keep] - predict[keep])),
        power_balance=abs(solution.input_power - solution.antenna_power - loss) / power,
        kcl_rel=solution.kcl_error,
        condition=solution.condition,
        manual5_rel=abs(zout[0] / (42.3249 - 0.448542j) - 1) if name == "manual5" else "",
    )


def study():
    for style in ("free", "fixed"):
        folder = BASE / style
        folder.mkdir(exist_ok=True, parents=True)
        for name, job, cards in cases():
            path = folder / (name + ".nec")
            path.write_text(serialize(name, job, cards, style))
            yield evaluate(name, path.read_text(), style)


if __name__ == "__main__":
    with (RESULTS / "networks.csv").open("w") as f:
        for i, row in enumerate(study()):
            if not i:
                w = csv.DictWriter(f, row.keys())
                w.writeheader()
            w.writerow(row)
            print(
                row["name"], row["style"], row["port_rel"], row["current_rel"], row["gain_max_db"]
            )
