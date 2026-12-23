"""Join measurements, public solver calls and controls. No solver or network needed."""

import csv
from io import StringIO
import math

from ..paired import dataset
from ..paired.native import ROOT, rows
from ..paired.report import HERE as PAIRED, ohms, require, table, value
from .engines import HERE

PREDICTIONS = ("nec2", "opennec", "default", "ek", "published")
OUTPUT = HERE / "comparisons.csv"


def compare(
    source,
    case,
    quantity,
    unit,
    measured,
    nec2,
    ek,
    opennec,
    default,
    *,
    metal="wire",
    onec=None,
    default_model="wire",
    published=None,
    method="",
):
    """Keep the bare controls visible but separate from actual material predictions."""
    return dict(
        source=source,
        case=case,
        quantity=quantity,
        unit=unit,
        measured=measured,
        nec2=nec2,
        opennec=opennec,
        default=default,
        ek=ek,
        published=published,
        nec2_and_ek_model=metal,
        opennec_model=onec or metal,
        default_model=default_model,
        published_model=method,
    )


def additional(solver):
    """Index the extra runs by the original observable, independent of file order."""
    is_ek = solver == "ek"
    yagi = table(HERE / f"{solver}-yagi.csv", "elements")
    hertel = table(HERE / f"{solver}-hertel.csv", "MHz")
    if is_ek:
        scans = rows(PAIRED / "ek-graded.csv")
        media = table(
            PAIRED / "medium.csv", "medium", "case", mesh="graded", solver="ek"
        )
        line = table(PAIRED / "feeder.csv", "beta_h", leg="36", solver="ek")
    else:
        scans = rows(HERE / "onec-scan.csv")
        media = table(HERE / "onec-media.csv", "medium", "case")
        line = table(HERE / "onec-feeder.csv", "beta_h")
    data = {}
    for (n,), r in yagi.items():
        case = f"{n} elements, 400 MHz"
        for q, k in (
            ("Forward gain relative to folded dipole", "relative_dB"),
            ("Front to back", "front_back_dB"),
            ("Rear rejection H plane", "H_dB"),
            ("Rear rejection E plane", "E_dB"),
        ):
            data["NBS TN 688", case, q] = float(r[k])
    for r in scans:
        case = f"{r['mhz']} MHz, {r['pol'].upper()}, {r['separation_m']} m"
        data["NBS TN 1089", case, "Minimum loss"] = float(r["loss_db"])
    for (name, k), r in media.items():
        if name == "vertical":
            source, case = "N6LF QEX 2009", f"7.2 MHz, {k} inches"
        else:
            source, case = "SPEAG 2013", k.replace("-", " MHz, ")
        data[source, case, "Feed impedance"] = ohms(r)
    for (h,), r in line.items():
        case = f"833.33 MHz, beta h = {h} rad"
        data["Iizuka and King", case, "Terminal reflection"] = value(
            r, "gamma_re", "gamma_im"
        )
    for (f,), r in hertel.items():
        key = ("Hertel", f"{f} MHz")
        data[(*key, "Feed impedance")] = ohms(r)
        data[(*key, "Broadside gain")] = 10 ** (float(r["G_y_dBi"]) / 10)
    return data


def measured_programs():
    ek, onec = additional("ek"), additional("onec")
    box = {}
    for name, mesh in (("onec-box", None), ("manual", "1"), ("manual", "2")):
        data = table(
            HERE / f"{name}.csv",
            "position",
            "frequency_mhz",
            **({"model": mesh} if mesh else {}),
        )
        box[mesh] = {
            f"{pos}, {f} MHz": value(r, "G_mS", "B_mS") for (pos, f), r in data.items()
        }
    line = {}
    for source, case, q, unit, model, obs, dx, default in dataset.primary():
        label = source, case, q
        if source == "Bhattacharya et al. via Burke":
            for mesh in ("1", "2"):
                yield compare(
                    source,
                    case,
                    q,
                    unit,
                    obs,
                    dx,
                    None,
                    box[None][case],
                    default,
                    metal="wire and patches",
                    default_model=model,
                    published=box[mesh][case],
                    method=f"NEC-5 model {mesh}",
                )
        else:
            if source == "Iizuka and King":
                if dx is not None:
                    line[case] = dx
                dx = line[case]
            yield compare(
                *label,
                unit,
                obs,
                dx,
                ek[label],
                onec[label],
                default,
                metal="wire graded" if "graded" in model else "wire",
                default_model=model,
            )


def beamwidths():
    printed = table(HERE / "beam.csv", "elements", "solver")
    archive = ROOT / "compatibility/validation/evidence/nbs.csv"
    data = table(archive, "elements", "solver", scenario="nominal")
    for n in ("3", "5"):
        for plane in "EH":
            key = plane + "_deg"
            measured = float(data[n, "nec2"]["NBS_" + key])
            dx, ek, onec = (
                float(printed[n, s][key]) for s in ("nec2", "ek", "opennec")
            )
            require(
                abs(dx - float(data[n, "nec2"][key])) < 0.1, "printed pattern precision"
            )
            yield compare(
                "NBS TN 688",
                f"{n} elements, 400 MHz",
                f"{plane}-plane beamwidth",
                "deg",
                measured,
                dx,
                ek,
                onec,
                float(data[n, "default"][key]),
            )


def numeric(v):
    if v is None:
        return ""
    require(math.isfinite(v), v)
    return f"{v:.10g}"


def serialize(result):
    row = {key: result[key] for key in ("source", "case", "quantity", "unit")}
    for field in ("measured", *PREDICTIONS):
        z = result[field]
        row[field + "_re"] = numeric(None if z is None else z.real)
        row[field + "_im"] = numeric(z.imag if isinstance(z, complex) else None)
    for key in (
        "nec2_and_ek_model",
        "opennec_model",
        "default_model",
        "published_model",
    ):
        row[key] = result[key]
    for field in PREDICTIONS:
        z = result[field]
        row[field + "_abs_difference"] = numeric(
            abs(z - result["measured"]) if z is not None else None
        )
    return row


def csv_text(results):
    output = StringIO()
    writer = None
    seen = set()
    for case in results:
        row = serialize(case)
        key = tuple(
            row[k]
            for k in ("source", "case", "quantity", "default_model", "published_model")
        )
        require(key not in seen, key)
        seen.add(key)
        if writer is None:
            writer = csv.DictWriter(output, fieldnames=list(row), lineterminator="\n")
            writer.writeheader()
        writer.writerow(row)
    return output.getvalue()
