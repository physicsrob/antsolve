"""Independent checks using saved raw rows and text extracted from the PDFs."""

import csv
import hashlib
import json
import math
import re
import statistics
import subprocess
from decimal import ROUND_HALF_UP, Decimal
from pathlib import Path

import pikepdf
from bs4 import BeautifulSoup

from .version import rev
from .bundle import PDFS

source = Path(__file__).resolve().parents[1] / "expanded"


def norm(text):
    return re.sub(r"\s", "", text).replace("−", "-").replace(" ", "")


def vals(text):
    text = norm(text).replace("≈", "").replace("≥", "")
    if text in ("—", ""):
        return None
    if "j" not in text:
        return float(text)
    r, i = re.split(r"(?<=[\d.])(?=[+-]j)", text)
    return complex(float(r), float(i.replace("j", "")))


def ndigits(s):
    t = norm(s).replace("≈", "")
    a = re.search(r"\d+(?:\.(\d+))?", t)
    return len(a[1] or "")


def rounded(t, d):
    return Decimal(str(round(t, 11))).quantize(Decimal(1).scaleb(-d), rounding=ROUND_HALF_UP)


def check_marks(article):
    count = 0
    for index, tr in enumerate(article.select("tbody tr")):
        cells = tr.select("td")
        if not tr.select_one(".lab"):
            continue
        target = 0
        comp = {}

        def verify():
            champion = min((x[1] for x in comp.values()), default=None) if len(comp) >= 2 else None
            for j, (cell, err) in comp.items():
                assert bool(cell.b) == (err == champion), (
                    article["id"],
                    index,
                    cell,
                    tr.get_text(" "),
                    err,
                    champion,
                )
                assert bool(cell.b) == ("win" in cell["class"])
            return int(champion is not None)

        for j, c in enumerate(cells):
            txt = c.get_text()
            if "lab" in c["class"]:
                continue
            if "meas" in c["class"]:
                count += verify()
                comp.clear()
                target = vals(txt)
                if "≥" in txt or "≤" in txt:
                    target = None
            elif c.select_one("sup") or norm(txt) == "—" or "≥" in txt or target is None:
                assert not c.b, (c, index)
            else:
                v = vals(txt)
                comp[j] = (c, rounded(abs(v - target), ndigits(txt)))
        count += verify()
    return count


def records(f):
    return list(csv.DictReader((source / f).open()))


def vec(r, name):
    return complex(float(r[name + "_re"]), float(r[name + "_im"] or "0"))


def check_cylinders(work, original):
    """Reconstruct the exported centimetres and both parts of each impedance directly."""
    mm = 299800 / (60 * 360)
    fields = {
        "measured": "measured",
        "nec2": "nec2",
        "opennec": "opennec",
        "nec2_EK": "ek",
        "default_gap": "default",
    }
    stations = [r for r in original if r["source"] == "Brown and Woodward"]
    with (work / "cylinder-controls.csv").open() as f:
        data = list(csv.DictReader(f))
    assert len(data) == 34
    for a in data:
        assert a["frequency_MHz"] == "60" and a["source"] == "Brown and Woodward"
    for figure, count, unit in (("5", 10, "cm"), ("13", 12, "ohm"), ("14", 12, "ohm")):
        out = [a for a in data if a["figure"] == figure]
        assert len(out) == count and all(a["unit"] == unit for a in out)
        height = figure == "5"
        quantity = "Upper X zero height" if height else "Impedance"
        inputs = [a for a in stations if a["quantity"] == quantity]
        measured = "re" if figure != "14" else "im"
        for row, src in zip(out, inputs, strict=True):
            assert row["quantity"] == {"5": quantity, "13": "Resistance", "14": "Reactance"}[figure]
            dims = re.findall(r"[DA]=([.\d]+) deg", src["case"])
            assert math.isclose(float(row["diameter_mm"]), float(dims[0]) * mm)
            if height:
                assert not row["height_m"]
            else:
                assert math.isclose(float(row["height_m"]), float(dims[1]) * mm / 1000)
            for new, old in fields.items():
                raw = src[f"{old}_{measured}"]
                if raw:
                    assert math.isclose(float(row[new]), float(raw) * (mm / 10 if height else 1))
                else:
                    assert not row[new]
    for surface in ("plane", "disk"):
        key = "default_coax_" + surface
        heights = [
            r for r in records(f"../coaxial/height-{surface}.csv") if r["role"] == "crossing"
        ]
        for out, src in zip(data[:10], heights, strict=True):
            assert math.isclose(float(out["diameter_mm"]), float(src["diameter_deg"]) * mm)
            assert math.isclose(float(out[key]), float(src["height_deg"]) * mm / 10)
        z = [
            r
            for r in records("../coaxial/brown.csv")
            if r["case"] == "curve_a"
            and r["level"] == "1"
            and bool(r["screen_m"]) == (surface == "disk")
        ]
        for real, imag, src in zip(data[10::2], data[11::2], z, strict=True):
            assert math.isclose(float(real["height_m"]), float(src["station"]) * mm / 1000)
            assert real["height_m"] == imag["height_m"]
            assert float(real[key]) == float(src["R_ohm"])
            assert float(imag[key]) == float(src["X_ohm"])


def disk_inputs():
    """Index predictions by physical inputs, independently of the scoring program's ordering."""
    cases = {r["OSF_id"]: r for r in records("../monopole/reserve.csv")}
    inputs = {}
    for file in ("grid", "plane", "default", "predictions"):
        for r in records(f"../monopole/{file}.csv"):
            key = r["OSF_id"]
            solver = r.get("solver", "default" if file == "default" else "research")
            if file == "grid":
                variant = {"2": "nominal", "1": "coarser"}[r["level"]]
            elif file == "plane":
                variant = "plane" if r["segments"] == "15" else "plane_" + r["segments"]
            elif r.get("model") == "plane":
                variant = "plane"
            elif float(r["MHz"]) != float(cases[key]["table_MHz"]):
                variant = "filename"
            elif float(r["pin_mm"]) == float(cases[key]["radius_mm"]):
                variant = "pin"
            else:
                variant = {"1": "nominal", "2": "finer"}[r["level"]]
            inputs[key, solver, variant] = r
    assert len(cases) == 14 and len(inputs) == 266
    return cases, inputs


def disk_response(row, sample, case, prediction):
    """Check both components and the sign of all three reference-plane translations."""
    role = sample["role"]
    hz = float(case[role + "_MHz"]) * 1e6
    assert all(float(r["MHz"]) == hz / 1e6 for r in (sample, row, prediction))
    left, right = int(sample["lo_Hz"]), int(sample["hi_Hz"])
    assert left <= hz < right
    measured = (vec(sample, "lo") * (right - hz) + vec(sample, "hi") * (hz - left)) / (right - left)
    assert abs(measured - vec(row, "raw_S11")) < 1e-12
    z = complex(float(prediction["R_ohm"]), float(prediction["X_ohm"]))
    assert z == complex(float(row["predicted_R_ohm"]), float(row["predicted_X_ohm"]))
    magnitude = math.hypot(z.real - 50, z.imag) / math.hypot(z.real + 50, z.imag)
    assert math.isclose(float(row["predicted_abs_S11"]), magnitude)
    assert math.isclose(float(row["measured_abs_S11"]), abs(measured))
    assert abs(float(row["abs_error"]) - abs(magnitude - abs(measured))) < 1e-12
    offset = float(case["offset_mm"]) / 1000
    for name, s in (("raw", 0), ("corrected", 1), ("reversed", -1)):
        phase = 2 * math.tau * hz * offset * s / 299792458
        g = measured * complex(math.cos(phase), math.sin(phase))
        d = (1 - g.real) ** 2 + g.imag**2
        r, x = 50 * (1 - abs(g) ** 2) / d, 100 * g.imag / d
        for k, expected in zip(
            ("R", "X", "dR", "dX", "abs_dZ"),
            (r, x, z.real - r, z.imag - x, math.hypot(z.real - r, z.imag - x)),
            strict=True,
        ):
            assert abs(float(row[f"{name}_{k}_ohm"]) - expected) < 1e-10
    for dest, src in (
        ("disk_radius_mm", "disk_mm"),
        ("wire_radius_mm", "radius_mm"),
        ("length_mm", "length_mm"),
        ("offset_mm", "offset_mm"),
    ):
        assert row[dest] == case[src]
    for k in ("level", "segments", "power_ratio", "coarse_power_ratio", "residual"):
        assert row[k] == prediction.get(k, "")
    assert row["pin_radius_mm"] == prediction.get("pin_mm", "")
    assert row["grid_area_ratio"] == prediction.get("area_ratio", "")
    assert row["power_defect"] == prediction.get("balance", prediction.get("power_defect", ""))
    return abs(measured), magnitude


def check_disks(work, doc, lines):
    cases, inputs = disk_inputs()
    samples = {(r["OSF_id"], r["role"]): r for r in records("../monopole/samples.csv")}
    with (work / "disk-comparisons.csv").open() as stream:
        predictions = list(csv.DictReader(stream))
    assert len(samples) == 28 and len(predictions) == 266
    primary = {}
    for r in predictions:
        key, solver, variant = r["OSF_id"], r["solver"], r["variant"]
        sample = samples[key, "filename" if variant == "filename" else "table"]
        response = disk_response(r, sample, cases[key], inputs.pop((key, solver, variant)))
        if variant == "nominal":
            primary[key, solver] = response
    assert not inputs and len(primary) == 56

    names = ("nec2", "opennec", "default")
    known = records("../../../experiments/lab/screen/measured.csv")
    z = {}
    for r in records("../monopole/open-grid.csv"):
        if int(r["level"]) == 2:
            z[r["disk_mm"], r["solver"]] = complex(float(r["R_ohm"]), float(r["X_ohm"]))
    for r in records("../coaxial/hynes.csv"):
        if int(r["level"]) == 1:
            z[r["station"], "default"] = complex(float(r["R_ohm"]), float(r["X_ohm"]))
    assert len(known) == 4 and len(z) == 12
    previous = []
    for r in known:
        radius = r["radius_mm"]
        reading = complex(float(r["deembed_R"]), float(r["deembed_X"]))
        previous.append(([float(radius)], [reading] + [z[radius, s] for s in names]))
    new = []
    for key, r in cases.items():
        dims = [float(r[k]) for k in ("table_MHz", "radius_mm", "length_mm", "disk_mm")]
        new.append((dims, [primary[key, "default"][0]] + [primary[key, s][1] for s in names]))
    for sel, values, line in zip(
        (".rod-table", ".disk-trials"), (previous, new), lines, strict=True
    ):
        cells = line.select("td")
        assert len(values) == int(cells[2].text)
        for i, c in enumerate(cells[3:], start=1):
            error = statistics.mean(abs(v[0] - v[i]) for _, v in values)
            assert Decimal(c.text) == rounded(error, ndigits(c.text))
        for tr, (dims, v) in zip(doc.select(sel + " tbody tr"), values, strict=True):
            td = tr.select("td")
            assert [vals(c.text) for c in td[: len(dims)]] == dims
            for c, x in zip(td[len(dims) :], v, strict=True):
                precision = ndigits(c.text)
                actual = vals(c.text)
                assert Decimal(str(actual.real)) == rounded(x.real, precision)
                assert Decimal(str(actual.imag)) == rounded(x.imag, precision)
    return 6


def check_squares(work, doc, lines):
    """Match the screen and image of each rod to the same measurement and feed."""
    measured = {r["height_mm"]: r for r in records("../york/table.csv")}
    images = {}
    for label, level in (("native", "1"), ("default", "2")):
        for r in records(f"rods-{label}.csv"):
            if r["case"] == "york" and r["level"] == level and r["solver"] != "ek":
                images[r["x"], r["solver"]] = r
    square = {(r["height_mm"], r["solver"], r["level"]): r for r in records("../square/wire.csv")}
    for path, name, level in [("predictions", "square", "2"), ("controls", "coarse", "1")]:
        for r in records(f"../square/{path}.csv"):
            if r["case"] == name:
                square[r["height_mm"], "default", level] = r
    with (work / "square-comparisons.csv").open() as stream:
        out = {(r["height_mm"], r["solver"]): r for r in csv.DictReader(stream)}
    assert len(measured) == 12 and len(square) == 72 and len(out) == 36 and set(images) == set(out)
    for (h, s), r in out.items():
        assert float(r["MHz"]) == float(measured[h]["MHz"]) == float(images[h, s]["MHz"])
        assert r["measured_image_R_ohm"] == measured[h]["measured_image_R_ohm"]
        assert float(r["infinite_R_ohm"]) == float(images[h, s]["real"])
        assert float(r["infinite_X_ohm"]) == float(images[h, s]["imag"])
        for key, level, prefix in (("square", "2", ""), ("coarse", "1", "coarse_")):
            source_row = square[h, s, level]
            assert float(r["MHz"]) == float(source_row["MHz"])
            assert math.isclose(float(r["span_mm"]), float(source_row["span_mm"]), rel_tol=1e-12)
            for part in ("R", "X"):
                assert float(r[f"{key}_{part}_ohm"]) == float(source_row[f"image_{part}_ohm"])
            assert r[prefix + "grid_segments"] == source_row.get("segments", "")
            assert r[prefix + "surface_unknowns"] == source_row.get("unknowns", "")
            assert r[key + "_power_ratio"] == source_row.get("power_ratio", "")
            expected = (
                float(source_row["balance"])
                if s == "default"
                else abs(float(source_row["power_ratio"]) - 1)
            )
            assert math.isclose(float(r[key + "_abs_defect"]), expected)
    solvers = ("nec2", "opennec", "default")
    for model, line in zip(("infinite", "square"), lines, strict=True):
        cells = line.select("td")
        assert int(cells[2].text) == len(measured)
        for s, c in zip(solvers, cells[3:], strict=True):
            loss = statistics.mean(
                abs(float(out[h, s][model + "_R_ohm"]) - float(m["measured_image_R_ohm"]))
                for h, m in measured.items()
            )
            assert Decimal(c.text) == rounded(loss, 2)
    tr = doc.select("table.square-rods tbody tr")
    if tr:
        for row, (h, m) in zip(tr, measured.items(), strict=True):
            cells = row.select("td")
            assert cells[0].text == h and float(cells[1].text) == float(m["MHz"])
            assert cells[2].text == m["measured_image_R_ohm"]
            for c, s in zip(cells[3:], solvers, strict=True):
                assert Decimal(c.text) == rounded(float(out[h, s]["square_R_ohm"]), 2)
    return 6


def csv_rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def check_overview(work, doc, lines):
    """The exported CSV must preserve every rank, omission and blank in both editions."""
    rows = csv_rows(work / "overview.csv")
    assert len(rows) == len(lines) * 3
    for i, tr in enumerate(lines):
        a, b, n, *cells = tr.select("td")
        title = a.get_text().removeprefix(a.span.get_text())
        assert len(cells) == 3
        ranked = any(cell.b for cell in cells)
        for j, (solver, cell) in enumerate(zip(("NEC-2", "OpenNEC", "Antsolve"), cells, strict=True)):
            record = rows[3 * i + j]
            if doc.select_one("#p20"):
                assert record["catalog_page"] == a.a["href"][2:]
            assert record["experiment"] == title and record["quantity"] == b.text
            assert record["n"] == n.text
            assert record["statistic"] == (
                "RMSE" if "RMS" in b.text else "MAPE" if b.text == "Frequency, %" else "MAE"
            )
            assert record["solver"] == solver
            assigned = record["lowest_displayed_error"]
            if cell.text == "—":
                assert record["role"] == "absent"
                assert not (assigned or record["error"] or record["displayed_error"])
                continue
            visible = cell.text.removesuffix("c")
            assert record["displayed_error"] == visible
            assert rounded(float(record["error"]), ndigits(visible)) == Decimal(visible)
            if cell.sup:
                assert record["role"] == "omitted material" and not assigned
            else:
                assert record["role"] == "prediction"
                assert assigned == (str(int(bool(cell.b))) if ranked else "")
    assert csv_rows(work / "sphere-patterns.csv") == records("sphere-map.csv")
    assert csv_rows(work / "cube-scattering.csv") == records("cube.csv")


def check_feeds(work, doc, original):
    """Recover the four predictions at each port and both impedance conventions."""
    cases = {}
    for row in original:
        if row["published_model"] == "NEC-5 model 1":
            place, f = row["case"].split(", ")
            cases[place, int(f.split()[0])] = {
                k: vec(row, k) for k in ("measured", "nec2", "opennec")
            }
    for algorithm, path, kind in (
        ("default_band", "../bond/sweep.csv", "finite"),
        ("default_coax", "../feedstudy/sweep.csv", "nominal"),
    ):
        for r in records(path):
            if r["case"] == kind:
                station = cases[r["position"], int(r["mhz"])]
                assert algorithm not in station
                station[algorithm] = complex(float(r["G_mS"]), float(r["B_mS"]))
    output = csv_rows(work / "box-comparisons.csv")
    assert len(output) == 64 and len(cases) == 16
    seen = set()
    for r in output:
        k = "corner" if r["position"] == "offset" else r["position"], int(r["MHz"])
        assert r["position"] in {"center", "offset"} and (k, r["model"]) not in seen
        seen.add((k, r["model"]))
        model, measured = cases[k][r["model"]], cases[k]["measured"]
        for prefix, y in (("", model), ("measured_", measured)):
            assert complex(float(r[prefix + "G_mS"]), float(r[prefix + "B_mS"])) == y
            z = complex(float(r[prefix + "R_ohm"]), float(r[prefix + "X_ohm"]))
            assert abs(z * y - 1000) < 1e-9
        assert abs(float(r["error_mS"]) - abs(model - measured)) < 1e-10
        difference = 1000 * abs(model - measured) / abs(model * measured)
        assert abs(float(r["error_ohm"]) - difference) < 1e-10
    if not doc.select_one("#p24"):
        return
    methods = ("nec2", "opennec", "default_band", "default_coax")
    for pg, cut in (("#p23", None), ("#p24", 1140)):
        printed = doc.select(pg + " .split-box tbody tr")
        inputs = [(k, v) for k, v in cases.items() if cut is None or k[1] == cut]
        for tr, ((place, f), values) in zip(printed, inputs, strict=True):
            cells = tr.select("td")
            assert cells[0].text == ("Center" if place == "center" else "Offset")
            if cut is None:
                assert int(cells[1].text) == f
            for cell, method in zip(cells[-5:], ("measured", *methods), strict=True):
                v = values[method]
                assert vals(cell.text) == complex(rounded(v.real, 2), rounded(v.imag, 2))
    averages = doc.select("#p24 .box-errors tbody tr")
    assert len(averages) == 6
    for i, tr in enumerate(averages):
        name = ("center", "corner", None)[i % 3]
        group = [v for k, v in cases.items() if name is None or name == k[0]]
        for cell, method in zip(tr.select("td")[1:], methods, strict=True):
            pairs = [(x["measured"], x[method]) for x in group]
            if i >= 3:
                pairs = [(1000 / a, 1000 / b) for a, b in pairs]
            assert Decimal(cell.text) == rounded(statistics.mean(abs(a - b) for a, b in pairs), 2)


def check_currents(work, doc, lines):
    """Recover the two modes separately from the plots and complex leg currents."""
    from ..ladder.probe import observations

    keys = ("nec2", "opennec", "default")
    ladder = source.parent / "ladder"
    legs = csv_rows(work / "rod-phasors.csv")
    assert legs == csv_rows(ladder / "rods.csv") and len(legs) == 235
    currents = {index: {"measured": pair} for index, pair, _ in observations()}
    for row in legs:
        if row["variant"] != "nominal":
            continue
        pair = currents[row["case"], float(row["beta_z_rad"])]
        assert row["solver"] not in pair
        pair[row["solver"]] = tuple(
            complex(float(row[k + "_re_mA_V"]), float(row[k + "_im_mA_V"])) for k in ("I1", "I2")
        )
    exported = csv_rows(work / "parallel-rods.csv")
    assert len(exported) == 30
    for line, mode, sign in zip(lines, ("common", "differential"), (1, -1), strict=True):
        diffs = {k: [] for k in keys}
        samples = [r for r in exported if r["quantity"] == mode + "_mA_V"]
        for (idx, pair), row in zip(currents.items(), samples, strict=True):
            assert idx == (row["case"], float(row["beta_z_rad"]))
            assert abs(float(row["z_mm"]) - idx[1] * 500 / math.pi) < 0.000001
            values = {k: abs(a + sign * b) / 2 for k, (a, b) in pair.items()}
            for k in ("measured", *keys):
                assert abs(float(row[k]) - values[k]) <= 0.00000051
            for k in keys:
                diffs[k].append(abs(values[k] - values["measured"]))
        cells = line.select("td")
        assert int(cells[2].text) == len(samples) == 15
        for k, cell in zip(keys, cells[3:], strict=True):
            assert Decimal(cell.text) == rounded(statistics.mean(diffs[k]), 2)
        # Check every entry of the long tables, in addition to the aggregate.
        target = "#p20" if sign == 1 else "#p21"
        if doc.select_one(target):
            printed = doc.select(target + " .stations tbody tr")
            for tr, r in zip(printed, samples, strict=True):
                cells = tr.select("td")
                assert Decimal(cells[1].text) == rounded(float(r["z_mm"]), 1)
                for k, cell in zip(("measured", *keys), cells[2:], strict=True):
                    assert Decimal(cell.text) == rounded(float(r[k]), 2)

    signals = csv_rows(work / "pickup-signals.csv")
    assert signals == csv_rows(ladder / "pickup.csv") and len(signals) == 270
    if doc.select_one("#p21"):
        rows = doc.select("#p21 table:last-of-type tbody tr")
        subset = {
            (r["orientation"], float(r["beta_z_rad"])): r
            for r in signals
            if r["case"] == "open250" and r["run"] == "refined"
        }

        def phasor(r, k):
            return complex(float(r[k + "_real_mA_V"]), float(r[k + "_imag_mA_V"]))

        pickups = [currents["open250", 0.25]["measured"]]
        pickups.append(tuple(phasor(subset["side", 0.25], k) for k in ("first", "second")))
        for bearing in ("toward", "side", "away"):
            sample, base = subset[bearing, 0.25], subset[bearing, 0]
            scale = phasor(base, "feed") / phasor(base, "probe1")
            pickups.append(tuple(scale * phasor(sample, k) for k in ("probe1", "probe2")))
        for tr, (a, b) in zip(rows, pickups, strict=True):
            for cell, sign in zip(tr.select("td")[1:], (1, -1), strict=True):
                assert Decimal(cell.text) == rounded(abs(a + sign * b) / 2, 2)
    return 6


def tuning_records(work, measured, inverse=False):
    """Identify each crossing from raw trials on both meshes before using its summary."""
    if inverse:
        source_name, name, trace_name = "cuts", "rod-cuts", "length"
        axis, fine, coarse = "cut_mm", "cut_mm", "coarse_mm"
        error, change, limit = "error_mm", "mesh_change_mm", 1
    else:
        source_name, name, trace_name = "comparison", "rod-resonances", "frequency"
        axis, fine, coarse = "MHz", "predicted_MHz", "coarse_MHz"
        error, change, limit = "error_pct", "mesh_change_pct", 0.25
    raw = csv_rows(work / f"{trace_name}-search.csv")
    predictions = csv_rows(work / f"{name}.csv")
    assert raw == records(f"../resonance/{trace_name}.csv")
    assert predictions == records(f"../resonance/{source_name}.csv")
    groups = {}
    for r in raw:
        k = (r["height_mm"], r["solver"], r["level"])
        groups.setdefault(k, []).append(r)
    checked = {}
    for p in predictions:
        h, solver = p["height_mm"], p["solver"]
        f = float(measured[h]["MHz"])
        assert f == float(p["measured_MHz"])
        assert p["status"] == p["coarse_status"] == "ok"
        for level, field in (("1", coarse), ("2", fine)):
            trials = groups.pop((h, solver, level))
            if inverse:
                assert all(float(t["MHz"]) == f for t in trials)
            best = min(trials, key=lambda t: abs(float(t["image_X_ohm"])))
            x = float(best["image_X_ohm"])
            a = float(best[axis])
            assert a == float(p[field]) and abs(x) <= 0.005 and float(best["image_R_ohm"]) > 0
            nearby = [t for t in trials if abs(float(t[axis]) - a) <= 0.0002 * a]
            for direction in (-1, 1):
                if direction * x <= 0:
                    assert any(
                        direction * (float(t[axis]) - a) > 0
                        and direction * float(t["image_X_ohm"]) > 0
                        for t in nearby
                    )
        for key in ("image_R_ohm", "image_X_ohm", "power_defect"):
            assert float(p[key]) == float(best[key])
        delta = a - float(p[coarse])
        shift = delta if inverse else 100 * delta / a
        err = a - float(h) if inverse else 100 * (a / f - 1)
        assert math.isclose(err, float(p[error])) and math.isclose(shift, float(p[change]))
        assert int(p["mesh_flag"]) == int(abs(shift) > limit)
        assert int(p["power_flag"]) == int(float(best["power_defect"]) > 0.01)
        checked[h, solver] = best
    assert not groups and len(checked) == 36
    return checked


def check_numeric_rows(shown, expected):
    for tr, row in zip(shown, expected, strict=True):
        for cell, number in zip(tr.select("td"), row, strict=True):
            assert Decimal(norm(cell.text)) == rounded(number, ndigits(cell.text))


def check_pins(work, doc, measured, inverse):
    controls = csv_rows(work / "rod-feeds.csv")
    original = [
        r for stem in ("york", "pins", "refined") for r in records(f"../feedstudy/{stem}.csv")
    ]
    fields = set().union(*original)
    assert controls == [{key: r.get(key, "") for key in fields} for r in original]
    selected = {r["case"]: r for r in controls if r["height_mm"] == "74"}
    if not doc.select_one("#p26"):
        return
    model = inverse["74", "default"]
    label = doc.select("#p26 .pin-test th")[2].text
    assert Decimal(label.split()[0]) == rounded(float(model["cut_mm"]), 2)
    for tr, name in zip(doc.select("#p26 .pin-test tbody tr"), ("R", "X"), strict=True):
        lead, *cells = tr.select("td")
        assert lead.text == name
        ref = float(measured["74"]["measured_image_R_ohm"]) if name == "R" else 0
        expected = [ref, float(model[f"image_{name}_ohm"])]
        expected.extend(float(selected[k][name + "_ohm"]) for k in ("coax", "pin1", "pin2"))
        assert [Decimal(norm(c.text)) for c in cells] == [rounded(v, 2) for v in expected]


def check_tuning(work, doc, lines):
    measured = {r["height_mm"]: r for r in records("../york/table.csv")}
    solvers = ("nec2", "opennec", "default")
    forward = tuning_records(work, measured)
    inverse = tuning_records(work, measured, True)
    check_pins(work, doc, measured, inverse)
    expected, lengths, errors = [], [], [[], [], []]
    for h, r in measured.items():
        row = [int(h)]
        for i, (observed, predicted) in enumerate(
            (("MHz", "MHz"), ("measured_image_R_ohm", "image_R_ohm"))
        ):
            ref = float(r[observed])
            vals = [float(forward[h, s][predicted]) for s in solvers]
            row += [ref, *vals]
            errors[i].append([abs(v - ref) * (100 / ref if i == 0 else 1) for v in vals])
        expected.append(row)
        cuts = [float(inverse[h, s]["cut_mm"]) for s in solvers]
        lengths.append([float(r["MHz"]), int(h), *cuts])
        errors[2].append([abs(v - int(h)) for v in cuts])
    full = doc.select_one("#p25")
    if full:
        shown = full.select(".resonances tbody tr")
    else:
        shown = doc.select("#p8 .brief-frequency tbody tr")
        expected = [expected[i][:5] for i in (0, 11)]
        lengths = [lengths[i] for i in (0, 11)]
    check_numeric_rows(shown, expected)
    check_numeric_rows(doc.select(".rod-cuts tbody tr"), lengths)
    for i, (tr, e) in enumerate(zip(lines, errors, strict=True)):
        means = [rounded(statistics.mean(series), 2) for series in zip(*e, strict=True)]
        assert [Decimal(c.text) for c in tr.select("td")[-3:]] == means
        if full:
            summary = (
                full.select(".tuning-errors tbody tr")[:2] + doc.select(".cut-errors tbody tr")
            )[i]
            assert [Decimal(c.text) for c in summary.select("td")[-3:]] == means
    if full:
        for kind, selector, shift_row, power_row in (
            ("comparison", ".tuning-errors", 2, 4),
            ("cuts", ".cut-errors", 1, 2),
        ):
            scores = records("../resonance/" + kind + ".csv")
            for i, flag in ((shift_row, "mesh_flag"), (power_row, "power_flag")):
                row = doc.select(selector + " tbody tr")[i]
                for cell, solver in zip(row.select("td")[-3:], solvers, strict=True):
                    count = sum(int(r[flag]) for r in scores if r["solver"] == solver)
                    assert cell.text == f"{count} / 12"
    return len(solvers) * len(errors)


def reconfirm(work, article):
    source_rows = records("comparisons.csv")
    check_feeds(work, article, source_rows)
    check_cylinders(work, source_rows)
    updated = list(csv.DictReader((work / "reconstructed.csv").open()))
    assert len(updated) == len(source_rows) == 487
    for old, new in zip(source_rows, updated, strict=True):
        assert all(new[k] == v for k, v in old.items() if not k.startswith("default_"))
        assert all(new["previous_" + k] == v for k, v in old.items() if k.startswith("default_"))
        if new["default_re"]:
            assert (
                abs(
                    abs(vec(new, "measured") - vec(new, "default"))
                    - float(new["default_abs_difference"])
                )
                < 1e-5
            )
    source_rows = updated
    specs = [
        ("NBS TN 688", "Forward gain relative to folded dipole"),
        ("Hertel", "Feed impedance"),
        ("Peters and Richmond", "G|B"),
        ("Popovic et al.", "G|B"),
        ("Ohio State via Stearns", "G|B"),
        ("Brown and Woodward", "Upper X zero height"),
        ("Brown and Woodward", "Impedance"),
        ("Bhattacharya et al. via Burke", "Feed admittance"),
        ("Iizuka and King", "Terminal reflection"),
        ("NBS TN 1089", "Minimum loss"),
        ("N6LF QEX 2009", "Feed impedance"),
        ("Mann", "Image resistance"),
        ("SPEAG 2013", "Feed impedance"),
        ("SPEAG 2013", "Liquid substitution"),
        None,
        ("Tulyathan", "Resonance shift"),
        None,
        None,
    ]
    lines = article.select("table.list tbody tr")
    check_overview(work, article, lines)
    assert len(lines) == 26
    n = check_currents(work, article, lines[21:23])
    n += check_tuning(work, article, lines[23:])
    lines = lines[:21]
    assert len(lines) == len(specs) + 3
    n += check_disks(work, article, lines[-2:])
    n += check_squares(work, article, lines[11:13])
    lines = lines[:11] + lines[12:-2]
    for idx, (spec, row) in enumerate(zip(specs, lines, strict=True)):
        cells = row.select("td")
        num = int(cells[2].text)
        if spec == ("Mann", "Image resistance"):
            continue  # Both versions are scored directly from the screen runs.
        if spec:
            ss, q = spec
            a = [v for v in source_rows if v["source"] == ss and v["quantity"] in q.split("|")]
            if idx == 3:
                a = [v for v in a if v["case"].startswith("coated")]
            if idx == 5:
                a = [v for v in a if float(v["case"].split("=")[1].split()[0]) <= 7]
            if idx == 7:
                a = [v for v in a if v["published_model"] == "NEC-5 model 1"]
            if idx == 8:
                a = [v for v in a if v["default_model"] == "tube m=3"]
        elif idx == 14:
            a = records("sphere-map.csv")
        else:
            a = [v for v in records("cube.csv") if v["figure"] == str(idx - 10)]
        assert len(a) == num, (idx, num, len(a))
        for j, (key, c) in enumerate(zip(["nec2", "opennec", "default"], cells[3:], strict=True)):
            if idx == 14:
                k = ["nec2_omitted_dB", "opennec_omitted_dB", "default_dB"][j]
                diffs = [abs(float(v["measured_dB"]) - float(v[k])) for v in a]
            elif idx >= 16:
                if key != "default":
                    assert c.text == "—"
                    continue
                diffs = [abs(float(v["measured_dBsm"]) - float(v["default_kernel_dBsm"])) for v in a]
            else:
                if any(not v[key + "_re"] for v in a):
                    assert c.text == "—"
                    continue
                diffs = [abs(vec(v, key) - vec(v, "measured")) for v in a]
            mean = (
                math.sqrt(statistics.mean(e**2 for e in diffs))
                if idx == 8
                else statistics.mean(diffs)
            )
            if idx == 5:
                mean *= 299800000 / (60000000 * 360) * 100
            actual = c.get_text().rstrip("cs")
            assert Decimal(actual) == rounded(mean, ndigits(actual)), (
                idx,
                key,
                actual,
                mean,
            )
            n += 1
    return n


def verify(work, name):
    file = work / PDFS[name]
    doc = BeautifulSoup((work / (name + ".html")).read_text(), "html.parser")
    art = doc.find_all("article")
    txt = subprocess.check_output(["pdftotext", "-layout", str(file), "-"], text=True)
    pages = [s for s in txt.split("\f") if s.strip()]
    assert len(pages) == len(art) == (27 if name == "catalog" else 8)
    assert all(z not in txt for z in ["file://", "/home/", "�", "@@", "undefined", "NaN"])
    assert all(
        w not in txt
        for w in [
            "Where the choice of model matters",
            "Gain looks right",
            "Two resonances, both",
            "`",
            "What changes when",
            "?",
        ]
    )
    layout = json.loads((work / (name + ".layout.json")).read_text())
    assert not layout["bugs"] and min(x["gap"] for x in layout["layout"]) >= 10
    internal = 0
    ext = set()
    nr = 0
    nb = 0
    with pikepdf.open(file) as pdf:
        assert len(pdf.pages) == len(pages) and not pdf.check()
        assert (
            pdf.Root.Lang == "en-US"
            and pdf.Root.MarkInfo.Marked
            and pdf.Root.StructTreeRoot
            and pdf.docinfo.Title == doc.title.text
        )
        assert not pdf.is_encrypted and "/OpenAction" not in pdf.Root
        with pdf.open_outline() as ol:
            for i, (pg, article, node, plain) in enumerate(
                zip(pdf.pages, art, ol.root, pages, strict=True), start=1
            ):
                # Check the rendered header independently of the HTML title and PDF metadata.
                assert plain.split(maxsplit=1)[0] == "Antsolve", (file.name, i, "page header")
                assert (
                    list(pg.MediaBox) == [0, 0, 612, 792]
                    and f"{i:02} / {len(art):02}" in plain
                    and plain.count(rev) == 1
                )
                assert (
                    norm(article.h1.get_text()) in norm(plain)
                    and str(node.title).startswith(str(i).zfill(2))
                    and node.destination[0].objgen == pg.obj.objgen
                )
                assert pdf.Root.Dests["/" + article["id"]][0].objgen == pg.obj.objgen
                assert "/AA" not in pg
                for _, font in pg.Resources.Font.items():
                    assert "/ToUnicode" in font
                    desc = (
                        font.DescendantFonts[0].FontDescriptor
                        if "/DescendantFonts" in font
                        else font.FontDescriptor
                    )
                    assert any(v in desc for v in ["/FontFile", "/FontFile2", "/FontFile3"])
                expected = {a["href"] for a in article.find_all("a")}
                actual = set()
                for x in pg.Annots:
                    assert x.Subtype == "/Link"
                    x0, y0, x1, y1 = map(float, x.Rect)
                    assert 0 < x0 < x1 < 612 and 0 < y0 < y1 < 792
                    if "/Dest" in x:
                        assert str(x.Dest) in pdf.Root.Dests
                        actual.add("#" + str(x.Dest)[1:])
                        internal += 1
                    else:
                        assert x.A.S == "/URI" and str(x.A.URI).startswith("https://")
                        ext.add(str(x.A.URI))
                        actual.add(str(x.A.URI))
                assert expected == actual, (i, expected - actual, actual - expected)
                if i == 1:
                    assert {"#p" + str(j) for j in range(2, len(art) + 1)} <= actual
                else:
                    assert "#p1" in actual
                if name == "catalog" and 2 <= i <= 20:
                    assert [h.get_text() for h in article.find_all("h2")] == [
                        "Experimental setup",
                        "Solver models",
                        "Measurements and predictions",
                    ]
                    assert all(
                        k in article.select_one(".models").get_text()
                        for k in ["NEC-2", "OpenNEC", "Antsolve"]
                    )
                    assert "Measured" in article.get_text()
                for tr in article.select("table tr"):
                    row = norm(tr.get_text())
                    assert row in norm(plain), (
                        i,
                        row,
                        [s for s in plain.split("\n") if norm(s).startswith(row[:5])],
                    )
                    nr += 1
                nb += check_marks(article)
    n = reconfirm(work, doc)
    assert n == 74
    print(
        f"{file.name} · {len(art)} pages · {nr} table rows incl. headings · {nb} ranked comparisons · {n} overview values independently recomputed"
    )
    print(
        f"{len(ext)} distinct external links verified against page sources. {internal} internal annotations and all outlines verified. Embedded fonts. SHA-256 {hashlib.sha256(file.read_bytes()).hexdigest()[:16]}"
    )
