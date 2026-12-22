"""The full set of experiments in publication order."""

from statistics import mean

from ..reconstruction.feed_bounds import line_floor
from . import graphics as g
from .data import (
    arrays,
    belgrade,
    bg,
    block,
    box,
    box2,
    box_url,
    coated,
    coax_impedances,
    cube,
    cube_err,
    cube_url,
    diameter_row,
    disk_z,
    dscan,
    feed_url,
    feeder,
    finite_rods,
    gain,
    gn,
    height_error,
    hert,
    hg,
    hz,
    image_rods,
    j_zero,
    jacket,
    ld7,
    ldelta,
    liq_url,
    liquid,
    loop_url,
    mann_url,
    metrics,
    mmdeg,
    nbs,
    peters,
    pipe_url,
    pscan,
    rad_url,
    range_url,
    read,
    rod_errors,
    rods,
    site,
    sl_bare,
    sl_cov,
    sl_zeros,
    sph,
    sph_map,
    sph_url,
    split_marker,
    split_row,
    stearns,
    vertical,
)
from .layout import (
    BRIEF_PAGES,
    CATALOG_PAGES,
    anchor,
    article,
    both,
    exp,
    headers,
    info,
    internal,
    keys,
    mae,
    means,
    note,
    para,
    pred,
    raw,
    render,
    score,
    scores,
    series,
    span,
    sub,
    table,
    three,
    val,
    vs,
)


def overview(compact=False):
    title = "NEC-Neo antenna validation"
    intro = "Fortran NEC-2, OpenNEC 2.5.1 and NEC-Neo Modern compared with published measurements."
    lines = []
    for pg, name, metric, n, nums, nd, mark in metrics():
        if compact:
            jump = next(
                target
                for limit, target in ((3, 2), (6, 3), (10, 4), (14, 5), (17, 6), (19, 7), (21, 8))
                if pg <= limit
            )
        else:
            jump = pg
        lines.append(
            score(
                [internal(span(f"{jump:02}", "pg") + name, jump), metric, str(n)],
                nums,
                nd,
                mark=mark,
            )
        )
    t = scores(["Page &nbsp; Experiment", "Quantity", "n"], lines, "list")
    before = f"""<p class="intro">{intro}</p><h2>Overview of errors by experiment</h2>
 <p class="keys">Mean absolute error over <i>n</i> readings, except for the two-wire feed (root mean square error). Select an experiment for the measurements and solver models.</p>"""
    after = """<p class="keys"><b>Bold</b> marks the lowest error among at least two comparable models. Ties at the displayed precision share bold. A dash means no result. A <b>c</b> marks an unranked control that omits a material.</p>
 <p class="keys">Some square and all circular wire grids in NEC-2 and OpenNEC fail the power balance check. Both cylinder rows use the Modern gap drive. Sphere errors cover the visible 15 dB of six patterns.</p>
 <p class="keys"><i>Z</i> is impedance. <i>G</i> and <i>B</i> are the real and imaginary parts of admittance. The page numbers are links.</p>"""
    if not compact:
        after += (
            "<nav>"
            + internal("22 &nbsp; Range data", 22)
            + internal("23 &nbsp; Cylinder and box data", 23)
            + internal(f"{CATALOG_PAGES} &nbsp; Methods and definitions", CATALOG_PAGES)
            + "</nav>"
        )
    else:
        after += note(
            "The full catalog gives individual readings, source references and sensitivity checks."
        )
    return article(
        1,
        "Overview &nbsp; / &nbsp; " + ("Summary" if compact else "Experiment index"),
        title,
        before + t + after,
        "December 2026 &nbsp;·&nbsp; "
        + ("Summary" if compact else "19 experiments")
        + " &nbsp;·&nbsp; Published measurements",
        "summ",
        BRIEF_PAGES if compact else CATALOG_PAGES,
    )


def yagi():
    forward = [
        pred([r["case"].split()[0], f"{b:.1f}"], r)
        for b, r in zip((0.4, 0.8, 1.2, 2.2, 3.2, 4.2), gain, strict=True)
    ]
    beam = []
    for n in (3, 5):
        for q, label, nd in [
            ("Front to back", "Front-to-back, dB", 2),
            ("E-plane beamwidth", "E-plane width, °", 1),
            ("H-plane beamwidth", "H-plane width, °", 1),
        ]:
            rr = next(
                x for x in arrays if x["quantity"] == q and x["case"].startswith(str(n) + " ")
            )
            beam.append(pred([str(n), label], rr, nd))
    return exp(
        2,
        "Wire antennas",
        "Yagi arrays at 400 MHz",
        para(
            "The National Bureau of Standards (NBS) measured six matched Yagis against a matched folded dipole at the same height, three wavelengths above ground. The boom lengths ranged from 0.4 to 4.2 wavelengths. NBS also reported radiation patterns for the shorter arrays."
        ),
        both(
            "Free-space, lossless wires with the published element spacings and lengths. The folded driver and reference each use two half-wave arms spaced 0.025 wavelengths apart. Each long wire has 21 segments.",
            "The same geometry and center drive, with Galerkin testing along the wires. Each solver calculates its own folded-dipole reference. All three omit the boom, matching hardware and range environment.",
        ),
        sub("Forward gain relative to the folded dipole, dB")
        + raw(["Elements", "Boom, λ"], forward, "tight")
        + sub("Front-to-back ratio and half-power beamwidth")
        + raw(["Elements", "Quantity"], beam, "tight left2")
        + note(
            "NBS estimated gain accuracy at 0.5 dB. The three-element director is 0.424λ in Table 1. Using 0.442λ from "
            + anchor("Fig. 9", nbs + "19")
            + " gives front-to-back ratios of 8.54, 8.54 and 9.07 dB, respectively. The as-built length is uncertain."
        ),
        anchor("P. P. Viezbicke, NBS TN 688, table 1", nbs + "17")
        + " &nbsp;·&nbsp; "
        + anchor("Pattern measurements, §3.6", nbs + "26")
        + " &nbsp;·&nbsp; "
        + anchor("Gain accuracy", nbs + "11"),
    )


def broadband():
    z = [[g.zeros(k)[i] for k in ["measured"] + keys] for i in (0, 1)]
    rr = [
        series("First resonance, MHz", z[0], 0),
        series("Second resonance, MHz", z[1], 0),
        pred("Z at 950 MHz, Ω", next(r for r in hz if r["case"] == "950 MHz"), 1),
    ]
    return exp(
        3,
        "Wire antennas",
        "Broadband dipole impedance and gain",
        para(
            "Hertel measured one dipole’s feed impedance and used two parallel dipoles 1.19 m apart to infer broadside gain. Each arm was 71.4 mm long with a radius of 0.5 mm. Two 3.2 mm feed pins were 8 mm apart. We sampled the published traces from 500 to 3750 MHz in 50 MHz steps."
        ),
        both(
            "An isolated lossless dipole in free space. Each arm has 18 segments and each pin has one. The voltage spans two equal segments between the pin bases.",
            "The same wire and feed geometry. All three use gain relative to accepted power and omit connectors, balun, cables and room reflections. Each resonance is a rising zero of reactance.",
        ),
        g.svg(
            378,
            g.panel,
            "Measured and predicted linear broadside gain from 0.5 to 3.75 GHz and reactance near the first resonance.",
            "Dots sample the measured traces. NEC-2 and OpenNEC overlap at this scale. We interpolated zero crossings on the same frequency grid for measurements and predictions.",
            "band",
        )
        + raw("Quantity", rr, "tight")
        + sub("Mean absolute errors over 66 frequencies")
        + scores(
            "Quantity",
            [
                means("Complex impedance, Ω", hz, 1),
                means("Broadside gain, linear", hg, 3),
            ],
            "tight",
        ),
        anchor("T. W. Hertel, Georgia Tech dissertation (2001), §7.2.6", hert + "188")
        + " &nbsp;·&nbsp; "
        + anchor("Measured traces", hert + "191"),
    )


def jacketed():
    def split(q):
        return [r for r in jacket if r["quantity"] == q]

    return exp(
        4,
        "Wire insulation",
        "Fully insulated dipole",
        para(
            "Peters and Richmond measured a 203.2 mm dipole with a 0.3175 mm wire radius and a 1.8542 mm jacket radius. Relative permittivity was 2.3. G and B were sampled at different frequencies."
        ),
        three(
            "Bare metal control. Each arm has 50 segments. The center drive spans 2 mm.",
            "The same wire with "
            + anchor("LD 7 insulation input", ld7)
            + " for the measured jacket.",
            "An axisymmetric field solution for the round conductor and its lossless jacket, with the same drive width. All three calculations use perfect metal.",
        ),
        g.pic(
            "jacket-comparison",
            "Conductance and susceptance against frequency for the measured and modeled coated dipole.",
            "The plot shows the resonance region. The errors use all 40 markers, including those outside this frequency window.",
            "jacket",
        )
        + raw(
            "Quantity",
            [pred("Resonance, MHz", j_zero, 0, mark="C__", prefix="≈")],
            "tight",
        )
        + scores(
            "Mean absolute error, mS",
            [
                means("Conductance G, 16 points", split("G"), mark="C__"),
                means("Susceptance B, 24 points", split("B"), mark="C__"),
                means("All 40 points", jacket, mark="C__"),
            ],
            "tight",
        )
        + note(
            "The falling zero of B is readable to about 9 MHz. The published NEC-4.2 result is near 620 MHz. The superscript c marks the bare-wire control."
        ),
        anchor("Peters and Richmond, figures 8–9", peters)
        + " &nbsp;·&nbsp; "
        + anchor("Stearns, published NEC-4.2 curve", stearns),
    )


def sleeve():
    return exp(
        5,
        "Wire insulation",
        "Monopole with a partial dielectric sleeve",
        para(
            "Popović, Djordjević and Kirćanski measured a 126.2 mm monopole of radius 3 mm, first bare and then with a sleeve over the top 100.1 mm. The sleeve had an outer radius of 5 mm and relative permittivity 2.1."
        )
        + g.sleeve_view(),
        three(
            "Bare metal in both runs. The rod and its mirror form a 252.4 mm dipole. All models double the dipole admittance to get the monopole result.",
            "The same 10.44 mm drive on the full dipole, with LD 7 on the covered sections only. The exposed center has five segments. Each outer section has 15.",
            "An axisymmetric tube with the sleeve ending 26.1 mm above the plane. The conductor, image convention and voltage span match the wire calculations.",
        ),
        sub("Resonance from the measured frequency grid, MHz")
        + raw(
            "State",
            [
                pred(name, r, 2, mark=m)
                for name, r, m in zip(
                    ["Bare", "Sleeved", "Frequency drop"], sl_zeros, ["", "C__", "C__"]
                )
            ],
            "tight",
        )
        + sub("Mean absolute errors in admittance components, mS")
        + scores(
            "Readings",
            [
                means("Bare, 22 readings", sl_bare),
                means("Sleeved, 23 readings", sl_cov, mark="C__"),
            ],
            "tight",
        )
        + note(
            "The markers bracketing each zero are about 50 MHz apart. The two grids give the bare curve an apparent 0.09 MHz shift. A separate Modern model with a coaxial opening gave 19.30 MHz. Dense sweeps gave 16.48 MHz with LD 7 and 27.62 MHz with the voltage band."
        ),
        anchor("Popović et al., figures 4a and 5", belgrade) + " &nbsp;·&nbsp; 45 readable markers",
    )


def insulated_loop():
    rr = [pred([r["quantity"], r["case"].split()[-1]], r, 2, mark="C__") for r in coated[:-1]]
    return exp(
        6,
        "Wire insulation",
        "Insulated square loop",
        para(
            "Ohio State measured a square loop with a perimeter of 203.2 mm. The round wire had a radius of 0.3175 mm and a jacket of outer radius 1.8542 mm and relative permittivity 2.3."
        )
        + g.loop_view(),
        three(
            "Bare wire, a 2 mm drive centered on one side and 24 segments per undriven side.",
            "Same loop and drive with LD 7 for the specified jacket radius and permittivity.",
            "The jacket follows the round wire around all four bends. Each bend radius is twice the jacket radius. The perimeter and 2 mm drive stay fixed. A thin-layer model accounts for polarization in the jacket.",
        ),
        sub("Admittance markers by perimeter in wavelengths, mS")
        + raw(["Component", "Perimeter / λ"], rr, "tight")
        + sub("Resonant perimeter in wavelengths")
        + raw(
            "Quantity",
            [pred("Falling zero of B", coated[-1], 3, mark="C__", prefix="≈")],
            "tight",
        )
        + note(
            "Mean errors were 5.03 mS bare, 1.35 mS with OpenNEC and 0.82 mS with Modern. The graph allows about ±0.010 in perimeter / λ. Varying the bend radius or drive width moved the Modern zero from 0.958 to 0.965."
        ),
        anchor("Ohio State measurements via S. Stearns, QEX (2024), figures 6–7", stearns),
    )


def diameter():
    rows_d = [diameter_row(i) for i in range(len(dscan))]
    labels = ["NEC-2", "OpenNEC", "Modern gap", "Coax + disk"]
    return exp(
        7,
        "Thick conductors",
        "Cylinder diameter and resonant height",
        para(
            "At 60 MHz Brown and Woodward measured the height above a 12 ft screen where each cylinder’s reactance fell through zero near maximum resistance. The base clearance was 13.9 mm."
        ),
        both(
            "A 6.35 mm pin feeds a wire of the cylinder’s radius above an infinite plane. The body has 12 segments and no explicit end plate.",
            "Flat ends, with a gap drive over an infinite plane or a coaxial pin through a 12 ft disk in air. "
            + internal("See the feeds on page 8", 8)
            + ".",
        ),
        g.diameter_view()
        + sub("Height at the upper zero of reactance, cm")
        + raw("Diameter, mm", rows_d, "dense", labels)
        + note(
            "Mean error on the first eight rods was 4.9 cm for both wire programs, "
            + render(height_error("gap"), 1)
            + " cm for the gap and "
            + render(height_error("disk"), 1)
            + " cm for coax + disk. At 16 segments both wire errors rose to 7.8 cm. A dash indicates no crossing in the scan."
        ),
        anchor(
            "Brown and Woodward, Proceedings of the IRE (1945), figure 1",
            pipe_url + "83",
        )
        + " &nbsp;·&nbsp; "
        + anchor("Figure 2", pipe_url + "84")
        + " &nbsp;·&nbsp; "
        + anchor("Figure 5, solid curve", pipe_url + "85"),
    )


def pipe_raws(level):
    rr = read("pipes-native.csv") + read("pipes-modern.csv")

    def values(k):
        data = {
            int(float(x["height"])): complex(float(x["R"]), float(x["X"]))
            for x in rr
            if x["diameter"] == "20.6"
            and x["role"] == "reading"
            and x["level"] == str(level)
            and x["solver"] == k
        }
        assert len(data) == 12
        return [data[i] for i in range(20, 241, 20)]

    return [values(k) for k in keys + ["ek"]]


def wide():
    table_a = []
    table_b = []
    labels = ["NEC-2", "OpenNEC", "NEC-2 EK", "Modern gap", "Coax + disk"]
    for i, level in enumerate((1, 2)):
        historical, opennec, gap, ek = pipe_raws(level)
        vv = [historical, opennec, ek, gap, coax_impedances("disk", level)]
        table_a.append(
            series(
                ["First mesh", "Finer mesh"][i],
                [val(pscan[4], "measured")] + [c[4] for c in vv],
                1,
            )
        )
        table_b.append(
            score(
                ["First mesh", "Finer mesh"][i],
                [
                    mean(abs(z - val(r, "measured")) for z, r in zip(vals, pscan, strict=True))
                    if None not in vals
                    else None
                    for vals in vv
                ],
                2,
            )
        )
    return exp(
        8,
        "Thick conductors",
        "Feed impedance of a 286 mm cylinder",
        para(
            "Brown and Woodward measured the complex feed impedance at 12 heights from 0.28 to 3.33 m. The cylinder diameter stayed at 286 mm and frequency at 60 MHz. A coaxial line below the 12 ft screen drove the center of the bottom plate."
        )
        + g.cylinder(),
        both(
            "A wire pin feeds a wire 45 times larger in radius over an infinite plane. The body goes from four to eight segments at 1.39 m. EK uses the extended NEC-2 kernel.",
            "Both models have flat ends. The gap model drives a 6.35 mm circle over an infinite plane. Coax + disk includes the pin, an air-filled line and a 12 ft disk in free space. The lab screen rested on soil.",
        ),
        sub("Feed impedance at 1.39 m, Ω")
        + raw("Mesh", table_a, "dense", labels)
        + sub("Mean absolute impedance error over 12 heights, Ω")
        + scores("Mesh", table_b, "tight", labels)
        + note(
            "The overview uses the gap model. The disk was refined only at 1.39 m. The two wire programs gave negative resistance on a separate surface mesh. "
            + internal("Page 23 lists all 12 heights.", 23)
        ),
        anchor("Brown and Woodward (1945), figures 13–14, curve A", pipe_url + "87")
        + " &nbsp;·&nbsp; "
        + anchor("NEC-2 wire limits", "https://www.nec2.org/part_3/secii.html"),
    )


def monopole():
    anchors = [pred(t, x) for t, x in zip(["Center", "Offset"], [box[2], box[10]])]
    err = []
    for label, a, b in [
        ("Center, 8 samples", box[:8], box2[:8]),
        ("Offset, 8 samples", box[8:], box2[8:]),
        ("Both, 16 samples", box, box2),
    ]:
        err.append(score(label, mae(a, keys + ["published"]) + mae(b, ["published"])))
    return exp(
        9,
        "Metal contacts",
        "Monopole on a conducting box",
        para(
            "Bhattacharya, Long and Wilton mounted a 60 mm monopole of radius 0.8 mm on a 100 mm metal cube. One feed was centered and one was 51.5 mm toward a corner along the diagonal. Measurements at eight frequencies per position were read from Burke’s replot."
        ),
        both(
            "Eight wire segments meet a box with an 11 × 11 grid per face. A 7.5 mm drive feeds the wire. An infinite plane replaces the 780 mm square ground sheet.",
            "A hollow rod shares its lower rim with the roof mesh. The box walls join the 780 mm square sheet. A 7.5 mm voltage band drives the base. The published NEC-5 models use different meshes and feeds.",
        ),
        g.bonded_view()
        + raw("Location at 1140 MHz, mS", anchors, "tight")
        + sub("Mean absolute admittance error, mS")
        + scores("Location", err, "dense", headers + ["NEC-5 (1)", "NEC-5 (2)"])
        + note(
            "The earlier Modern wire and patch model averaged 6.73 mS at the center and 2.01 mS off center. With the same rod diameter and drive width, the new model improves seven of eight offset predictions and two of eight center predictions. The overall mean rises from 4.37 to 4.84 mS."
        ),
        anchor("Bhattacharya et al. (1987)", box_url)
        + " &nbsp;·&nbsp; Burke, <i>NEC-5 Validation Manual</i>, p. 33, figs. 3.1.3–4",
    )


def line():
    coefficients = [pred(str(length), r, 3) for r, length in zip(feeder, [57, 86, 115, 143, 172])]
    return exp(
        10,
        "Close conductors",
        "Dipole fed by a two-wire line",
        para(
            "Iizuka and King varied the dipole half-length at 833.33 MHz. The brass tubes were 6.36 mm in diameter on 12.70 mm centers. They reported the terminal admittance Y at the arms. We converted it to a voltage reflection coefficient Γ = (Y<sub>c</sub> − Y) / (Y<sub>c</sub> + Y) with Y<sub>c</sub> = 6.33 mS."
        ),
        both(
            "Straight wires turn 90° at the arms. Each 450 mm feeder leg has 36 intervals. A 12.70 mm bridge at the bottom carries the source. A wave fit along the line gives reflection at the arms.",
            "Round tubes with 4.77 mm bends and a 3.50 mm drive, through angular order three. All fits use currents 90–360 mm below the arms.",
        ),
        sub("Complex voltage reflection at the dipole terminals")
        + raw("Half-length, mm", coefficients, "tight", headers[:2] + ["Modern tube"])
        + scores(
            "Reflection error",
            [means("Root mean square", feeder, 3, rms=True)],
            "tight",
        )
        + g.pic(
            "feeder-current",
            "Calculated current density on the tube cross section and comparison of reflection errors for uniform and varying circumferential current.",
            "Modern tube current and reflection errors for two angular resolutions.",
            "feeder",
        )
        + note(
            "RMS errors were 0.112 with Modern wires, 0.117 with uniform tube current and 0.089 with varying current. Four of five tube estimates missed the 0.05 target. This balanced fixture does not establish common-mode accuracy."
        ),
        anchor(
            "Iizuka and King, Journal of Research of the NBS 66D (1962), case II",
            feed_url,
        ),
    )


def height():
    ex = [pred(x["case"].split()[0], x) for x in site if x["case"].endswith(", V, 30 m")]
    err = [
        means(name, [x for x in site if code in x["case"]])
        for name, code in [
            ("Horizontal, 18 scans", ", H,"),
            ("Vertical, 18 scans", ", V,"),
            ("Both, 36 scans", ""),
        ]
    ]
    return exp(
        11,
        "Antenna range",
        "Minimum path loss in a receiver height scan",
        para(
            "NBS fixed one dipole at 2 m and varied the receiver height. The lab recorded the lowest loss for each combination of six frequencies, three separations and two polarizations."
        )
        + g.range_view(),
        both(
            "Two dipoles over a perfect plane, each with 17 segments graded from a 10 mm center. Received power comes from the load current. Source and load are 100 Ω.",
            "Same antennas and plane. Modern converts two-port admittance to transmission at 100 Ω. Each solver scans in 1 cm steps and selects its own minimum.",
        ),
        sub("Minimum loss, vertical polarization at 30 m, dB")
        + raw("Frequency, MHz", ex, "dense")
        + scores("Mean absolute error, dB", err, "dense")
        + note(
            "The error table includes all three separations. Each solver fell within the NBS measurement allowance of ±1.47 dB on 34 of 36 scans. "
            + internal("Page 22 lists all 36 minima.", 22)
        ),
        anchor("R. G. FitzGerrell, NBS TN 1089 (1985), table 1", range_url + "14")
        + " &nbsp;·&nbsp; "
        + anchor("Measurement allowance", range_url + "12"),
    )


def radials():
    differences = [a - b for a, b in zip(vs(vertical[-1]), vs(vertical[0]))]
    contact = read("../contact/predictions.csv")[0]
    assert contact["case"] == "count" and contact["count"] == "4" and contact["clearance_mm"] == "0"
    touch = complex(float(contact["R_ohm"]), float(contact["X_ohm"]))
    return exp(
        12,
        "Lossy ground",
        "Vertical antenna with four elevated radials",
        para(
            "At 7.2 MHz, Rudy Severns raised the feed and all four radials of a 33.5 ft aluminum vertical. The radials were 33 ft lengths of insulated 18 AWG wire. The three readings below are feed impedances for the above-ground positions."
        )
        + g.radial_view(),
        both(
            "Sommerfeld ground. The vertical uses a 1 inch diameter and 17 segments. Each radial has 16 segments and a 0.512 mm core radius.",
            "Same 100 mm drive and graded wires. All use soil with εᵣ = 30 and σ = 0.015 S/m and omit the base, feed line, choke and unspecified coating.",
        ),
        sub("Feed impedance and change from the lowest to highest position, Ω")
        + raw(
            "Hub height",
            [
                pred(x["case"].split(", ")[1].replace("inches", "in"), x, mark="CCC")
                for x in vertical
            ]
            + [series("48 in minus 6 in", differences, mark="CCC")],
            "tight",
        )
        + sub("Mean absolute impedance error for the three heights, Ω")
        + scores(
            "Wire segments",
            [
                means("Graded, 100 mm drive", vertical, mark="CCC"),
                score("Uniform arm cuts, 100 mm drive", [10.18, None, 2.23], mark="CCC"),
                score("Equal cuts, wider drive", [1.82, None, 2.32], mark="CCC"),
            ],
            "tight",
        )
        + note(
            "The overview uses graded segments. All three omit the insulation (c). With the radials on the soil, Severns measured 137 + j14.9 Ω. A separate research model gave "
            + render(touch)
            + " Ω assuming a 0.5 mm jacket with εᵣ = 2.3 touching flat soil. The jacket and contact profile are unknown."
        ),
        anchor("R. Severns, QEX (2009), part 3, tables 1–2", rad_url)
        + " &nbsp;·&nbsp; "
        + anchor(
            "Soil estimates, part 2",
            "https://antennasbyn6lf.com/ARRL_articles/QEX%20Jan-Feb%202009%20Ground%20systems%20part-2.pdf",
        ),
    )


def screen():
    rr = [
        series([x["case"].split()[0], x["case"].split()[2]], v)
        for x, v in zip(rods, finite_rods, strict=True)
    ]
    return exp(
        13,
        "Ground screens",
        "Rod resistance above a finite metal screen",
        para(
            "Mann mounted twelve rods of diameter 6.35 mm on a 1.22 m square screen. We used each measured resonance frequency as input and compared twice the feed resistance, as in the experiment."
        ),
        both(
            "A wire rod meets a square wire grid, refined near the feed. Both programs also ran an image dipole for the infinite plane.",
            "An open tube joins the square metal sheet. A voltage band matches the driven wire interval. The infinite plane uses a round image dipole.",
        ),
        sub("Finite square only · equivalent dipole resistance at measured resonance, Ω")
        + raw(
            ["Height, mm", "MHz"],
            rr,
            "dense square-rods",
            ["NEC-2 grid", "OpenNEC grid", "Modern sheet"],
        )
        + sub("Mean absolute resistance error, Ω")
        + scores(
            "Rods",
            [
                score("Infinite plane, all twelve", rod_errors(image_rods)),
                score("Square, all twelve", rod_errors(finite_rods)),
                score("Square, six shortest", rod_errors(finite_rods[:6])),
                score("Square, four longest", rod_errors(finite_rods[-4:])),
            ],
            "dense",
        )
        + note(
            "These are the same twelve rods. Each wire program missed the 1% power check on ten of the finer grids. With the finite square, mean absolute reactance at measured resonance was 4.53 Ω for both wire codes and 5.39 Ω for Modern."
        ),
        anchor("Mann, University of York (1993), table 2.3", mann_url),
    )


def tank():
    rr = [pred([x["case"].split()[0], x["case"].split()[-1].title()], x) for x in liquid]
    return exp(
        14,
        "Lossy media",
        "Dipoles above two calibration liquids",
        para(
            "SPEAG tested three dipoles of nominal length 161, 149 and 51.5 mm in increasing frequency order. Each dipole stayed in place for both liquid recipes, called “head” and “body”."
        )
        + g.liquid_view(),
        both(
            "The "
            + anchor("GN 2 ground input", gn)
            + " takes the measured permittivity and conductivity. Each 3.6 mm diameter dipole has 25 graded wire segments and a 2 mm drive.",
            "Open-ended round tubes with the same 2 mm drive. A 2 mm tank wall of assumed relative permittivity 3.7 touches the liquid. All models omit tank edges, feed hardware and end tuning.",
        ),
        sub("Complex feed impedance, Ω")
        + raw(["MHz", "Liquid"], rr, "dense left2")
        + sub("Impedance change from head to body liquid, Ω")
        + raw("Frequency, MHz", [pred(r["case"].split()[0], r) for r in ldelta], "dense")
        + note(
            "The mean errors across the six impedances were 12.01, 12.01 and "
            + render(mae(liquid)[2])
            + " Ω in solver order. "
            + internal(f"Page {CATALOG_PAGES} gives the wall and mesh checks.", CATALOG_PAGES)
        ),
        "SPEAG calibration certificates (2013) &nbsp;·&nbsp; "
        + " &nbsp;·&nbsp; ".join(
            anchor(f"{mhz} MHz", liq_url + str(p)) for mhz, p in [(835, 53), (900, 62), (2450, 87)]
        ),
    )


def sphere():
    def onecut(f, gap):
        pair = [x for x in sph if int(x["gap_mm"]) == gap and int(x["MHz"]) == f]
        assert len(pair) == 19 and (pair[0]["angle"], pair[-1]["angle"]) == ("0", "180")
        vs = [
            float(pair[0][k]) - float(pair[-1][k])
            for k in [
                "measured_dB",
                "nec2_omitted_dB",
                "opennec_omitted_dB",
                "modern_dB",
                "authors_dB",
            ]
        ]
        if gap == 10 and f == 8700:
            vs[0] = 14.5
            return series(["8.70", "10"], vs, 1, mark="CC__", prefix="≥ ", sign=True, no_rank=True)
        return series([render(f / 1000, 2), str(gap)], vs, 1, mark="CC__", sign=True)

    return exp(
        15,
        "Finite dielectrics",
        "Dipole beside a dielectric sphere",
        para(
            "Rolly et al. measured the E-plane pattern of two 9 mm dipole arms next to a 19 mm sphere with εᵣ = 6. The distance from the feed center to the sphere surface was 5, 10 or 20 mm."
        ),
        both(
            "Bare dipole controls. Neither wire program accepts the finite sphere. The assumed wire radius is 0.5 mm and the center drive is 2 mm.",
            "A round dipole coupled to a lossless sphere of the stated volume. The same drive and radius are used. All models omit the connector and foam support.",
        ),
        g.pic(
            "sphere-beam",
            "At a gap of 10 mm the main lobe faces toward the sphere at 8.70 GHz and away at 9.74 GHz.",
            "Gap 10 mm. Radius is relative power. The table uses the separate dB map.",
            "sphere",
        )
        + sub("Axial level toward the sphere minus level away, dB")
        + raw(
            ["GHz", "Gap, mm"],
            [onecut(f, gap) for f in (8700, 9740) for gap in (5, 10, 20)],
            "dense",
            headers + ["Published"],
        )
        + note(
            "Positive favors the sphere. The −15 dB plot floor limits one reading. At 8.70 GHz the published bare dipole already favored that side by 1.50 dB. At 20 mm the measured change of 0.14 dB is below plot precision."
        ),
        anchor("Rolly et al., Scientific Reports (2013), figure 1", sph_url + "2")
        + " &nbsp;·&nbsp; "
        + anchor("Polar plot", sph_url + "4")
        + " &nbsp;·&nbsp; "
        + anchor("Measured and published dB maps", sph_map),
    )


def loaded_loop():
    measured, modern = split_marker("G")
    _, susceptance = split_marker("B")
    br = [
        series(name, [-x for x in vs(r, keys + ["published"])], 2, mark="CC__")
        for r, name in zip(block, ["PTFE, εᵣ = 2.1", "Eccoflo-HiK, εᵣ = 10"])
    ]
    return exp(
        16,
        "Finite dielectrics",
        "Wire loop with a dielectric block",
        para(
            "Tulyathan measured a half-loop on a 4 ft square aluminum sheet with and without a centered block. The full loop, including its image, had a perimeter of 12.09 inches."
        )
        + g.svg(
            337,
            g.layout,
            "Metal half-loop and centered block on a conducting sheet. In the full loop the split specimen has PTFE on the left and HiK on the feed side.",
            "The full block is 2.36 in wide, 1.02 in deep and 2.60 in high. The drive is 3.175 mm wide.",
            "loop",
        ),
        both(
            "Both model the closed loop of 0.8128 mm wire. Both omit the block, so resonance stays fixed.",
            "Round wire with smooth bends. The split block has two lossless halves sharing a face, with HiK nearest the feed.",
        ),
        sub("Resonance decrease relative to the empty loop, %")
        + raw("Material", br + [split_row(True)], "tight", headers + ["Tulyathan"])
        + sub("Conductance at a measured point near each peak, mS")
        + raw(
            "Material",
            [
                pred(name, r, 2, mark=mark)
                for name, r, mark in zip(
                    ["Empty", "PTFE", "Eccoflo-HiK"], bg, ["___", "CC_", "CC_"]
                )
            ]
            + [series("PTFE + HiK", [measured, None, None, modern])],
            "tight",
        )
        + note(
            f"The overview includes both uniform blocks. For the split block, Modern gives {render(susceptance, 2, True)} mS at the measured zero of susceptance. Its zero is 1.1% higher in frequency."
        ),
        anchor("P. Tulyathan, Ohio State University (1976), apparatus", loop_url + "19")
        + " &nbsp;·&nbsp; "
        + anchor("PTFE", loop_url + "23")
        + " &nbsp;·&nbsp; "
        + anchor("Eccoflo-HiK", loop_url + "25")
        + " &nbsp;·&nbsp; "
        + anchor("Split", loop_url + "27"),
    )


def scattering():
    def sample(fig, angle):
        r = next(r for r in cube if int(r["figure"]) == fig and int(r["receiver_deg"]) == angle)
        return [float(r[k]) for k in ("measured_dBsm", "modern_kernel_dBsm", "authors_CDM_dBsm")]

    def one(fig, angle, label):
        a, b, c = sample(fig, angle)
        return series(label, [a, None, None, b, c])

    err = [
        score(label, [None, None] + cube_err(fig))
        for fig, label in zip(
            [6, 7, 8],
            [
                "Co-polar, 90° / 0°  (27)",
                "Co-polar, 30° / −45°  (27)",
                "Cross-polar, 30° / −45°  (25)",
            ],
        )
    ]
    err.append(
        score(
            "Cross-polar, all samples  (27)",
            [None, None] + cube_err(8, True),
            mark="__LL",
        )
    )
    return exp(
        17,
        "Dielectric scattering",
        "Scattering from a polyethylene cube",
        para(
            "Eyraud et al. illuminated a 79.9 mm polyethylene cube at 2 GHz. The receiver measured the original and perpendicular polarizations from −130° to +130°. There was no antenna or feed on the cube."
        ),
        both(
            "No corresponding finite dielectric model. Removing the cube would remove the entire scatterer, so no control values are reported.",
            "A plane wave drives the dielectric matrix directly. Each face has 8 × 8 cells split into triangles. We used measured εᵣ = 2.30 and fitted no scale or angle.",
        ),
        g.pic(
            "cube-scattering",
            "Measured and modeled radar cross sections for two cuts. The minima in the perpendicular polarization differ in direction by about ten degrees.",
            "Values in dB relative to 1 m². CDM is the authors’ coupled dipole model.",
            "cube",
        )
        + sub("Radar cross section at a receiver angle of 0°, dBsm")
        + raw(
            "Incidence / rotation",
            [one(6, 0, "Co-polar, 90° / 0°"), one(7, 0, "Co-polar, 30° / −45°")],
            "dense",
            headers + ["CDM"],
        )
        + scores("Mean absolute error, dB", err, "dense", headers + ["CDM"])
        + note(
            "The last two rows use the same cut. At −10° the measured signal was below −50 dBsm. At 0° both models were below that floor and the measurement was −31.95 dBsm. Including both points gives lower bounds."
        ),
        anchor(
            "C. Eyraud et al., Radio Science 43 (2008), RS4018, table 1 and figures 6–8",
            cube_url,
        ),
    )


def metal_data():
    rr = [
        series(render(k * mmdeg / 1000, 3), vs(r) + [z], 1)
        for k, r, z in zip(range(20, 241, 20), pscan, disk_z, strict=True)
    ]
    cubevals = [
        pred(
            [("Center" if "center" in r["case"] else "Offset"), r["case"].split()[1]],
            r,
            2,
        )
        for r in box
    ]
    main = (
        "<h2>Wide cylinder at 60 MHz</h2>"
        + note(
            "Heights start at the screen. Impedances in Ω use the first wire mesh, finer Modern gap mesh and first Modern coax mesh. The shortest rod’s resistance was unresolved. "
            + internal("Setup and feed diagram", 8)
            + "."
        )
        + raw("Height, m", rr, "dense", ["NEC-2", "OpenNEC", "Modern gap", "Coax + disk"])
        + "<h2>Monopole on a 100 mm metal cube</h2>"
        + note(
            "Admittances in mS. The second mounting is 51.5 mm from the center. The readings come from the published measurement curves in the NEC-5 manual. "
            + internal("Model settings and published NEC-5 errors", 9)
            + "."
        )
        + raw(["Position", "MHz"], cubevals, "dense split-box")
    )
    return article(
        23,
        "Data tables &nbsp; / &nbsp; Experiments 07 and 08",
        "Cylinder and box measurements",
        main,
        anchor("Brown and Woodward, figs. 13–14", pipe_url + "87")
        + " &nbsp;·&nbsp; Burke, LLNL-SM-791163 (2019), p. 33",
        "raws",
    )


def methods():
    fields = read("../liquid/measurements.csv")
    paired_liquids = [(fields[i], fields[i + 1]) for i in (0, 2, 4)]
    attrs = [
        info(
            a["MHz"],
            a["length_mm"],
            a["axis_to_liquid_mm"],
            a["permittivity"] + " / " + a["conductivity_S_m"],
            b["permittivity"] + " / " + b["conductivity_S_m"],
        )
        for a, b in paired_liquids
    ]
    errors = [
        means(f"{fr} MHz", [r for r in liquid if r["case"].startswith(fr)])
        for fr in ["835", "900", "2450"]
    ]
    main = """<h2>Measurements and comparison rules</h2>
 <p>Some measurements come from digitized graphs. Extra digits preserve the calculation. They do not establish measurement precision. Readings from one fixture can share systematic errors.</p>
 <p>For ordinary wires the Fortran NEC2DX reference and OpenNEC test the field at segment centers. Modern weights the field along each wire with its current basis functions.</p>
 <p>Bold marks the closest result at the displayed precision. For Z = R + jX or Y = G + jB we use the distance in the complex plane. We calculate averages from unrounded data.</p>
 <p>Controls (c) and bounds have no rank. LD 7 counts as insulation. “Published” identifies the authors’ predictions.</p>"""
    main += (
        "<h2>Liquid properties and sensitivity checks</h2>"
        + note(
            "For the "
            + internal("six dipole readings on page 14", 14)
            + ", h is the axis-to-liquid distance. The last two columns list measured relative permittivity and conductivity in S/m for the two liquid recipes."
        )
        + table(
            ["MHz", "Length, mm", "h, mm", "Head, εᵣ / σ", "Body, εᵣ / σ"],
            attrs,
            "tight",
        )
        + sub("Mean absolute impedance error for the two liquids at each frequency, Ω")
        + scores("Frequency", errors, "tight")
    )
    main += para(
        "The original wire models averaged 12.01 Ω in NEC-2 and 13.75 Ω in Modern. Uniform arm segments gave 20.97 and 13.68 Ω. With the round tubes fixed, Modern averaged 13.71 Ω without the wall and "
        + render(mae(liquid)[2])
        + " Ω with it. The liquid-change error fell from 1.39 to "
        + render(mae(ldelta)[2])
        + " Ω. The wall permittivity is an assumption."
    )
    minimum = [line_floor(val(row, "measured"), val(row, "modern"), 50) for row in liquid[-2:]]
    main += para(
        "Moving the feed plane along an ideal 50 Ω line preserves reflection magnitude. At 2450 MHz, even independent shifts leave the two Modern errors at or above "
        + render(minimum[0])
        + " Ω and "
        + render(minimum[1])
        + " Ω."
    )
    main += "<h2>Pattern readings and study records</h2>" + para(
        "For the "
        + internal("dipole and sphere", 15)
        + ", reading polar radius as relative power gave 0.41 dB mean error against 38 points on the published dB map. Reading it as amplitude gave 3.30 dB. At 10 mm and 8.70 GHz, increasing εᵣ from 6.0 to 6.3 shifted the peak by 62°."
    )
    main += '<div class="boxed"><p>From the Git checkout, run <code>python -S -m research.validation.publication --html-only</code> for both editions and the four CSV files with predictions and controls.</p></div>'
    return article(
        CATALOG_PAGES,
        "Methods &nbsp; / &nbsp; Reference",
        "Measurement and scoring methods",
        main,
        "Independent NEC-Neo project, unaffiliated with Lawrence Livermore National Laboratory",
        "reference",
    )


def range_data():
    cuts = [
        [
            (x["case"].split()[0], x["case"].split(", ")[2].split()[0], x)
            for x in site
            if f", {pol}," in x["case"]
        ]
        for pol in ("H", "V")
    ]
    dual = []
    for (f, m, r), (f2, m2, s) in zip(*cuts, strict=True):
        assert (f, m) == (f2, m2)
        dual.append(pred([f, m], r) + pred([], s))
    quarter = ["Meas."] + headers
    comp = table(["MHz", "m"] + quarter * 2, dual, "duo")
    comp = comp.replace(
        "<thead>",
        '<thead><tr><th colspan="2">Setup</th><th colspan="4">Horizontal polarization</th><th colspan="4">Vertical polarization</th></tr>',
    )
    errors = []
    for i, p in enumerate(("Horizontal", "Vertical")):
        for sep in (3, 10, 30):
            errors.append(means([p, f"{sep} m"], [r for f, m, r in cuts[i] if int(m) == sep]))
    main = para(
        "Each group of four columns compares the measured minimum with three predictions in dB. The first two columns give frequency and antenna separation. "
        + internal("Page 11 describes the setup and solvers.", 11)
    )
    main += (
        comp
        + "<h2>Mean absolute error over six frequencies, dB</h2>"
        + scores(["Polarization", "Separation"], errors, "dense")
    )
    main += note(
        "Bold values are selected separately for each polarization. Each calculated minimum uses the solver’s own receiver height. The experiment reports the minimum loss without the height at which it occurred."
    )
    return article(
        22,
        "Data tables &nbsp; / &nbsp; Experiment 10",
        "Minimum path loss for all 36 scans",
        main,
        anchor("NBS TN 1089, table 1, measured columns", range_url + "14")
        + " &nbsp;·&nbsp; "
        + internal("Setup and models", 11),
        "raws",
    )
