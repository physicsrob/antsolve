"""Replay example 1 from Burke and Poggio's NEC-2 User's Guide.

https://nec2.org/part_3/examples/ex1.html

A second, small, intentionally separate interpreter for a free-space linear
wire with tag zero and absolute segment selection. It exercises order, charge
and near fields. Printed data are selected numerical anchors from ex1.out.
"""

import csv

import numpy as np

from ..deck_credits import benchmark
from ..tensor.near import charge
from ..tensor.near import fields as near_fields
from ..tensor.wire import C0, Plan
from .deck import fields, fixed, free
from .engine import normrel, prepare
from .models import RESULTS, ROOT, Model, Wire, corpus


def fixture(style):
    records = [
        ("GW", 0, 7, 0.0, 0.0, -0.25, 0.0, 0.0, 0.25, 0.001),
        ("GE", 0),
        ("EX", 0, 0, 4, 0, 1.0),
        ("XQ",),
        ("LD", 0, 0, 4, 4, 10.0, 3e-9, 5.3e-11),
        ("PQ",),
        ("NE", 0, 1, 1, 15, 0.001, 0.0, 0.0, 0.0, 0.0, 0.01786),
        ("EN",),
    ]
    emit = fixed if style == "fixed" else free
    lines = [emit(card) for card in records]
    if style == "free":
        lines[0] = lines[0].replace(" ", ",").replace(",", " ", 1)
        lines[1] = "GE"
    title = "CE Reconstructed guide example 1, two successive requests\n"
    return benchmark("example1") + title + "\n".join(lines) + "\n"


def events(text, style):
    wire = None
    geometry = False
    drive = ()
    loads = ()
    charges = False
    end = False
    result = []
    for line in text.splitlines():
        if not line.strip() or line[:2] in ("CM", "CE"):
            continue
        if end:
            raise ValueError("Multiple jobs")
        key, i, f = fields(line, style, ("PQ", "NE", "XQ"))
        if key == "GW" and wire is None and i[0] == 0 and i[1] > 0 and f[6] > 0:
            wire = Wire(*i, tuple(f[:3]), tuple(f[3:6]), f[6])
        elif key == "GE" and wire and not geometry and not any(i + f):
            geometry = True
        elif (
            key == "EX"
            and geometry
            and i[0] == i[1] == i[3] == 0
            and 1 <= i[2] <= wire.n
            and not any(f[2:])
        ):
            drive = ((0, i[2], complex(f[0], f[1])),)
        elif (
            key == "LD"
            and geometry
            and not loads
            and i[:2] == [0, 0]
            and 1 <= i[2] <= i[3] <= wire.n
        ):
            loads = ((*i, *f[:3]),)
        elif key == "PQ" and geometry and not any(i + f):
            charges = True
        elif key in ("NE", "XQ") and drive:
            if key == "XQ" and any(i + f):
                raise ValueError("Nonzero XQ outside this trace")
            if key == "NE" and (i[:3] != [0, 1, 1] or i[3] <= 0):
                raise ValueError("Only a line of near-field samples")
            model = Model((wire,), drive, 299.8, loads=loads)
            result.append((key, model, charges, (i, f) if key == "NE" else None))
        elif key == "EN" and not any(i + f):
            end = True
        else:
            raise ValueError(f"Outside the example 1 trace subset {line}")
    if not end or not result:
        raise ValueError("Missing execution or termination")
    return result


def evaluate(model, frequency, request):
    p = Plan(model)
    g = p.geometry(frequency=frequency)
    _, _, _, abc = p.solve(g)
    current = abc[0] + abc[2]
    i = p.feeds[0]
    zin = p.voltage[i] / current[i]
    pin = 0.5 * (p.voltage[i] * current[i].conjugate()).real
    loss = 0.5 * np.sum(p.model_loads(g).real * abs(current) ** 2)
    rho = charge(g, abc, frequency)
    values = dict(
        feed=zin, input_W=pin, wire_loss_W=loss, radiated_W=pin - loss, first_current=current[0]
    )
    if request:
        i, f = request
        points = np.asarray(f[:3]) + np.arange(i[3])[:, None] * np.asarray(f[3:])
        e, _ = near_fields(g, abc, points)
        values.update(first_charge=rho[0], Ez_feed=e[0, 2], Ex_mid=e[7, 0], Ez_tip=e[-1, 2])
    return values


def phasor(magnitude, degrees):
    return magnitude * np.exp(1j * np.deg2rad(degrees))


def published():
    return [
        dict(
            feed=82.6979 + 46.306j,
            input_W=0.0046029,
            radiated_W=0.0046029,
            first_current=0.0023592 - 0.0016881j,
        ),
        dict(
            feed=92.6979 + 41.9407j,
            input_W=0.0044773,
            wire_loss_W=0.000483,
            radiated_W=0.0039943,
            first_current=0.0023241 - 0.001379j,
            first_charge=1.8292e-11 + 3.1761e-11j,
            Ez_feed=phasor(13.042, -175.10),
            Ex_mid=phasor(385.92, -113.51),
            Ez_tip=phasor(380.32, -121.43),
        ),
    ]


def guide():
    out = ROOT / "benchmarks/guide"
    out.mkdir(exist_ok=True)
    for style in ["free", "fixed"]:
        path = out / f"example1_{style}.nec"
        path.write_text(fixture(style))
        trace = events(path.read_text(), style)
        for (trigger, m, pq, req), ref in zip(trace, published(), strict=True):
            base = evaluate(m, m.f * 1e6, req)
            diagnostic = evaluate(m, C0, req)
            for metric, target in ref.items():
                a, b = base[metric], diagnostic[metric]
                yield dict(
                    style=style,
                    trigger=trigger,
                    pq=pq,
                    metric=metric,
                    published_real=target.real,
                    published_imag=target.imag,
                    model_real=a.real,
                    model_imag=a.imag,
                    relative=abs(a / target - 1),
                    matched_wavelength_rel=abs(b / target - 1),
                )


def near():
    import PyNEC

    for name in (
        "manual1_loaded",
        "half",
        "off_center",
        "phased",
        "skew",
        "folded",
        "loop_16",
        "grid",
        "yagi",
    ):
        job = dict(corpus())[name]
        params = (
            (0, 1, 1, 15, 0.001, 0.0, 0.0, 0.0, 0.0, 0.01786)
            if name == "manual1_loaded"
            else (0, 4, 3, 4, 0.031, 0.046, 0.057, 0.043, 0.072, 0.063)
        )
        for kind in ("E", "H"):
            c = prepare(PyNEC, job)
            (c.ne_card if kind == "E" else c.nh_card)(*params)
            pat = c.get_near_field_pattern(0)
            points = np.stack([pat.get_x(), pat.get_y(), pat.get_z()], axis=-1)
            target = np.stack([pat.get_field_x(), pat.get_field_y(), pat.get_field_z()], axis=-1)
            p = Plan(job)
            g = p.geometry()
            abc = p.solve(g)[3]

            def calc(order, nodes):
                return near_fields(g, abc, points, order=order, nodes=nodes)[kind == "H"]

            predicted = calc("legacy", 48)
            fine = calc("gauss", 96)
            coarse = calc("gauss", 48)
            yield dict(
                name=name,
                kind=kind,
                samples=len(points),
                peak=float(abs(target).max()),
                reference_rel=normrel(predicted, target),
                max_abs=abs(predicted - target).max(),
                transformed_rel=normrel(fine, target),
                refinement=normrel(fine, coarse),
            )


if __name__ == "__main__":
    for name, gen in [("guide", guide), ("near", near)]:
        with (RESULTS / (name + ".csv")).open("w") as out:
            for i, row in enumerate(gen()):
                if not i:
                    w = csv.DictWriter(out, row.keys())
                    w.writeheader()
                w.writerow(row)
