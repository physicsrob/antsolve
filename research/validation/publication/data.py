"""Predeclared observations, direct source links and overview metrics."""

import csv
from pathlib import Path
from statistics import mean

from ..coaxial.height import DEGREE, SCREENS, results as height_results
from ..monopole.open_grids import reference
from ..monopole.score import dataset
from ..reconstruction.compare import comparison
from ..roundloops.samples import dots
from ..split.check import decreases
from ..square.wire_check import dataset as screen_dataset
from .layout import keys, mae, render, series, vs

data = Path(__file__).parents[1] / "expanded"


def read(name):
    with open(data / name) as f:
        return list(csv.DictReader(f))


allrows = comparison()
sph = read("sphere-map.csv")
cube = read("cube.csv")
assert (len(allrows), len(sph), len(cube)) == (487, 114, 81)
coupled = read("../ladder/comparison.csv")
specimens = read("../york/table.csv")
resonances = {(r["height_mm"], r["solver"]): r for r in read("../resonance/comparison.csv")}
cut_lengths = {(r["height_mm"], r["solver"]): r for r in read("../resonance/cuts.csv")}


def rod_values(results, specimen, key):
    return [float(results[specimen["height_mm"], solver][key]) for solver in keys]


def tuning_errors(results, field):
    def error(row, solver):
        value = float(results[row["height_mm"], solver][field])
        if field == "image_R_ohm":
            value -= float(row["measured_image_R_ohm"])
        return abs(value)

    return [mean(error(row, key) for row in specimens) for key in keys]


morita_url = "https://www.worldradiohistory.com/Archive-IRE/50s/IRE-1951-12.pdf#page=139"


def current_rows(mode):
    return [row for row in coupled if row["quantity"] == mode + "_mA_V"]


def current_errors(mode):
    rows = current_rows(mode)
    return [mean(abs(float(r[k]) - float(r["measured"])) for r in rows) for k in keys]


def rows(name, q=None, **opts):
    return [
        r
        for r in allrows
        if r["source"] == name
        and (q is None or r["quantity"] in ([q] if isinstance(q, str) else q))
        and all(r[k] == v for k, v in opts.items())
    ]


# Published sources from the study log, with original PDF locators.
nbs = "https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote688.pdf#page="
range_url = nbs.replace("688", "1089")
hert = "https://www.hertel.us/publications/thesis.pdf#page="
peters = "https://archive.org/download/DTIC_ADA124364/DTIC_ADA124364.pdf#page=43"
stearns = "https://www.fars.k6ya.org/docs/Stearns_K6OIK-Insulated_Wire_Models_Part_1_Lossless_Insulations-QEX-Nov_Dec_2024.pdf#page=9"
belgrade = (
    "https://archive.org/download/radioelectronice00unse_6/radioelectronice00unse_6.pdf#page=46"
)
pipe_url = "https://www.worldradiohistory.com/Archive-IRE/40s/IRE-1945-04.pdf#page="
box_url = "https://doi.org/10.1109/TAP.1987.1144172"
feed_url = "https://nvlpubs.nist.gov/nistpubs/jres/66D/jresv66Dn6p775_A1b.pdf#page=3"
rad_url = "https://www.antennasbyn6lf.com/ARRL_articles/QEX%20Mar-Apr%202009%20Ground%20systems%20part-3.pdf#page=2"
mann_url = "https://etheses.whiterose.ac.uk/id/eprint/21047/1/333712.pdf#page=100"
liq_url = "https://dlcdnet.asus.com/pub/ASUS/EeePAD/ME581C/Cer_CE_K015.pdf#page="
sph_url = "https://www.nature.com/articles/srep03063.pdf#page="
sph_map = "https://arxiv.org/pdf/1309.6286#page=5"
loop_url = "https://etd.ohiolink.edu/acprod/odb_etd/ws/send_file/send?accession=osu1751460070493946&disposition=inline#page="
cube_url = "https://www.fresnel.fr/perso/chaumet/articlepdf/Eyraud_RS_08.pdf#page=6"
ld7 = "https://github.com/maurymarkowitz/OpenNEC/blob/8ae388e305db7d1b1e2d0f4075e449e022793405/tests/ld7_insulated_test.deck"
gn = "https://www.nec2.org/part_3/cards/gn.html"
# Model selections. One row per observation in each aggregate.
arrays = rows("NBS TN 688")
gain = rows("NBS TN 688", "Forward gain relative to folded dipole")
hz = rows("Hertel", "Feed impedance")
hg = rows("Hertel", "Broadside gain")
jacket = rows("Peters and Richmond", ["G", "B"])
j_zero = rows("Peters and Richmond")[-1]
partial = rows("Popovic et al.")
sl_quants = [x for x in partial if x["quantity"] in ("G", "B")]
sl_cov = [x for x in sl_quants if "partial" in x["default_model"]]
sl_bare = [x for x in sl_quants if x not in sl_cov]
sl_zeros = [x for x in partial if x not in sl_quants]
coated = rows("Ohio State via Stearns")
dscan = rows("Brown and Woodward", "Upper X zero height")
pscan = rows("Brown and Woodward", "Impedance")


def coax_impedances(ground, level):
    z = {
        float(r["station"]): complex(float(r["R_ohm"]), float(r["X_ohm"]))
        for r in read("../coaxial/brown.csv")
        if r["case"] == "curve_a"
        and (float(r["screen_m"]) if r["screen_m"] else None) == SCREENS[ground]
        and int(r["level"]) == level
    }
    stations = [int(r["case"].split("A=")[1].split()[0]) for r in pscan]
    assert stations == list(range(20, 241, 20))
    assert set(z) == (set(stations) if level == 1 else {100})
    return [z.get(h) for h in stations]


disk_z = coax_impedances("disk", 1)
bk = "Bhattacharya et al. via Burke"
box = rows(bk, published_model="NEC-5 model 1")
box2 = rows(bk, published_model="NEC-5 model 2")
feeder = rows("Iizuka and King", default_model="tube m=3")
site = rows("NBS TN 1089")
vertical = rows("N6LF QEX 2009")
rods = rows("Mann")
liquid = rows("SPEAG 2013", "Feed impedance")
ldelta = rows("SPEAG 2013", "Liquid substitution")
split_observed, split_model = decreases()
disk_rods = list(reference())
disk_trials = list(dataset())
screen_trials = list(screen_dataset())
disk_z_errors = [mean(abs(v[0] - v[i]) for _, v in disk_rods) for i in range(1, 4)]
disk_magnitude_errors = [
    mean(trial[k, "nominal"]["abs_error"] for trial in disk_trials) for k in keys
]


def screen_rows(model):
    for i, original in enumerate(rods):
        group = screen_trials[3 * i : 3 * i + 3]
        assert [r["solver"] for r in group] == keys
        m = float(group[0]["measured_image_R_ohm"])
        assert abs(m - vs(original)[0]) < 1e-8
        assert int(original["case"].split()[0]) == group[0]["height_mm"]
        yield [m, *(r[model + "_R_ohm"] for r in group)]


finite_rods = list(screen_rows("square"))
image_rods = list(screen_rows("infinite"))


def rod_errors(points):
    return [mean(abs(v[0] - v[j]) for v in points) for j in range(1, 4)]


def split_row(with_published=False):
    values = [split_observed, 0.0, 0.0, split_model]
    if with_published:
        values.append(None)
    return series("PTFE + HiK", values, 2, mark="CC__" if with_published else "CC_")


def split_marker(component):
    """Read at the printed component's own x. The G and B markers are offset."""
    ((x, measured),) = ((x, v) for name, x, v in dots("split") if name == component)
    (row,) = (
        r for r in read("../split/solves.csv") if r["variant"] == "main" and r["role"] == component
    )
    assert abs(x - float(row["x"])) < 1e-10
    return measured, float(row[f"{component}_mS"])


block = rows("Tulyathan", "Resonance shift")
bg = rows("Tulyathan", "G")
bz = rows("Tulyathan", "Falling B zero (high uses nearest dot)")
assert [
    len(x)
    for x in [
        gain,
        hz,
        hg,
        jacket,
        sl_cov,
        sl_bare,
        sl_zeros,
        coated,
        dscan,
        pscan,
        box,
        box2,
        feeder,
        site,
        vertical,
        rods,
        liquid,
        ldelta,
        block,
        bg,
        bz,
    ]
] == [6, 66, 66, 40, 23, 22, 3, 6, 10, 12, 16, 16, 5, 36, 3, 12, 6, 3, 2, 3, 3]


def sphere_err(rr=sph):
    return [
        mean(abs(float(x["measured_dB"]) - float(x[col])) for x in rr)
        for col in ("nec2_omitted_dB", "opennec_omitted_dB", "default_dB", "authors_dB")
    ]


def cube_err(n, clip=False):
    rr = [
        r
        for r in cube
        if r["figure"] == str(n)
        and (
            clip
            or all(
                r[k] != "<-50" for k in ("measured_dBsm", "default_kernel_dBsm", "authors_CDM_dBsm")
            )
        )
    ]

    def value(r, k):
        return float(r[k].lstrip("<"))

    return [
        mean(abs(value(r, "measured_dBsm") - value(r, k)) for r in rr)
        for k in ["default_kernel_dBsm", "authors_CDM_dBsm"]
    ]


mmdeg = DEGREE * 1000
height_lab, height_models = height_results()
diameters = [float(r["case"].split("=")[1].split()[0]) for r in dscan]
assert diameters == list(height_lab)
for diameter, record in zip(diameters, dscan, strict=True):
    lab, _, _, gap = vs(record)
    assert lab == height_lab[diameter] and abs(gap - height_models["gap"][diameter]) < 1e-6


def converted(rr, scale):
    return [x * scale if x is not None else None for x in rr]


def diameter_row(index, suffix=""):
    d = diameters[index]
    heights = vs(dscan[index]) + [height_models["disk"][d]]
    return series(render(d * mmdeg, 1) + suffix, converted(heights, mmdeg / 10), 1)


def height_error(name):
    return mean(abs(height_models[name][d] - height_lab[d]) for d in diameters[:8]) * mmdeg / 10


def cylinder_controls():
    """One scalar per column, with R and X on adjacent rows of the same trial."""
    yield (
        "source",
        "figure",
        "frequency_MHz",
        "diameter_mm",
        "height_m",
        "quantity",
        "unit",
        "measured",
        "nec2",
        "opennec",
        "nec2_EK",
        "default_gap",
        "default_coax_plane",
        "default_coax_disk",
    )
    keys = ["nec2", "opennec", "ek", "default"]
    for d, r in zip(diameters, dscan, strict=True):
        heights = vs(r, keys) + [height_models[name][d] for name in ("plane", "disk")]
        yield (
            r["source"],
            "5",
            60,
            d * mmdeg,
            None,
            r["quantity"],
            "cm",
            *converted(heights, mmdeg / 10),
        )
    for row, plane, disk in zip(pscan, coax_impedances("plane", 1), disk_z, strict=True):
        h = float(row["case"].split("A=")[1].split()[0])
        dimensions = (60, 20.6 * mmdeg, h * mmdeg / 1000)
        values = vs(row, keys) + [plane, disk]
        yield (row["source"], 13, *dimensions, "Resistance", "ohm", *(z.real for z in values))
        yield (row["source"], 14, *dimensions, "Reactance", "ohm", *(z.imag for z in values))


def metrics():
    # Page, experiment, measured quantity, n, summary, decimal places, controls.
    return [
        (2, "Yagi arrays", "Forward gain, dB", 6, mae(gain), 2, ""),
        (3, "Broadband dipole", "Impedance, Ω", 66, mae(hz), 1, ""),
        (4, "Insulated dipole", "G and B, mS", 40, mae(jacket), 2, "C__"),
        (5, "Partial sleeve", "G and B, mS", 23, mae(sl_cov), 2, "C__"),
        (6, "Insulated loop", "G and B, mS", 5, mae(coated[:-1]), 2, "C__"),
        (
            7,
            "Cylinder diameter",
            "Height, cm",
            8,
            converted(mae(dscan[:8]), mmdeg / 10),
            1,
            "",
        ),
        (8, "Wide cylinder", "Impedance, Ω", 12, mae(pscan), 1, ""),
        (9, "Monopole on a box", "Admittance, mS", 16, mae(box), 2, ""),
        (10, "Two-wire feed", "Reflection, RMS", 5, mae(feeder, rms=True), 3, ""),
        (11, "Range height scans", "Minimum loss, dB", 36, mae(site), 2, ""),
        (12, "Elevated radials", "Impedance, Ω", 3, mae(vertical), 2, "CCC"),
        (13, "Rods, infinite plane", "R at measured f, Ω", 12, rod_errors(image_rods), 2, ""),
        (13, "Rods, finite square", "R at measured f, Ω", 12, rod_errors(finite_rods), 2, ""),
        (14, "Dipoles over liquid", "Impedance, Ω", 6, mae(liquid), 2, ""),
        (14, "Liquid substitution", "Change in Z, Ω", 3, mae(ldelta), 2, ""),
        (15, "Dipole and sphere", "Pattern, dB", 114, sphere_err()[:3], 2, "CC_"),
        (16, "Uniform blocks", "Shift, pct. points", 2, mae(block), 2, "CC_"),
        (
            17,
            "Cube scattering",
            "Co-polar, 90°, dB",
            27,
            [None, None, cube_err(6)[0]],
            2,
            "",
        ),
        (
            17,
            "Cube scattering",
            "Co-polar, 30°, dB",
            27,
            [None, None, cube_err(7)[0]],
            2,
            "",
        ),
        (18, "125 mm monopole", "Impedance, Ω", 4, disk_z_errors, 2, ""),
        (19, "Rod and disk sizes", "Reflection magnitude", 14, disk_magnitude_errors, 4, ""),
        (20, "Coupled rods", "Common, mA/V", 15, current_errors("common"), 2, ""),
        (21, "Coupled rods", "Differential, mA/V", 15, current_errors("differential"), 2, ""),
        (25, "Rods, resonance", "Frequency, %", 12, tuning_errors(resonances, "error_pct"), 2, ""),
        (
            25,
            "Rods, resonance",
            "R at predicted f, Ω",
            12,
            tuning_errors(resonances, "image_R_ohm"),
            2,
            "",
        ),
        (
            26,
            "Rods, target frequency",
            "Cut length, mm",
            12,
            tuning_errors(cut_lengths, "error_mm"),
            2,
            "",
        ),
    ]
