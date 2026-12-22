"""Selected measured values. All aggregates are shared with the full catalog."""

from . import graphics as g
from . import disks
from . import coupled, tuning
from .catalog import overview
from .data import (
    arrays,
    belgrade,
    block,
    box,
    box_url,
    coated,
    cube,
    cube_url,
    diameter_row,
    disk_z,
    feed_url,
    feeder,
    finite_rods,
    gain,
    hert,
    hz,
    j_zero,
    jacket,
    liq_url,
    liquid,
    loop_url,
    mann_url,
    mmdeg,
    nbs,
    peters,
    pipe_url,
    pscan,
    rad_url,
    range_url,
    rods,
    site,
    sl_zeros,
    sph,
    sph_map,
    split_row,
    stearns,
    vertical,
)
from .layout import BRIEF_PAGES, anchor, article, keys, note, pred, raw, series, vs


def entry(i, name, url, setup, old, new, results):
    def line(w, t):
        return f"<div><strong>{w}</strong><p>{t}</p></div>"

    legacy = (
        line("NEC-2 / OpenNEC", old)
        if isinstance(old, str)
        else line("NEC-2", old[0]) + line("OpenNEC", old[1])
    )
    return (
        f'<section><h2>{i:02d} &nbsp; {anchor(name, url)}</h2><div class="details">'
        + line("Setup", setup)
        + legacy
        + line("Antsolve", new)
        + "</div>"
        + results
        + "</section>"
    )


def group(page, title, tag, entries):
    return article(
        page,
        "Summary &nbsp; / &nbsp; Experiments " + tag,
        title,
        "".join(entries),
        "Selected readings &nbsp;·&nbsp; Experiment titles link to the published sources.",
        "summarypage",
        BRIEF_PAGES,
    )


def antennas():
    rr = [pred("Gain, " + r["case"].split()[0] + " elements", r) for r in gain]
    pattern = [
        pred(
            "Front-to-back, " + str(n) + " elements",
            next(
                x
                for x in arrays
                if x["quantity"] == "Front to back" and x["case"].startswith(str(n) + " ")
            ),
        )
        for n in (3, 5)
    ]
    y = entry(
        1,
        "Yagi arrays at 400 MHz",
        nbs + "17",
        "NBS measured gain relative to a folded dipole at three wavelengths above ground. The front-to-back ratio compares 0° and 180°.",
        "Lossless wires in free space with a folded driver and a folded reference dipole.",
        "Same wires, tested along each segment. All three omit the boom and matching hardware.",
        raw("Quantity, dB", rr + pattern, "dense"),
    )
    z = [[g.zeros(k)[i] for k in ["measured"] + keys] for i in (0, 1)]
    d = entry(
        2,
        "Broadband dipole impedance and gain",
        hert + "188",
        "Hertel measured feed impedance on one dipole and inferred broadside gain from a pair. Each arm was 71.4 mm long. The two feed pins were 8 mm apart.",
        "An isolated dipole with 18 segments per arm and a voltage across the pin bases.",
        "Same wire and feed. All three omit the balun, cables and room reflections. The 66 samples are 50 MHz apart. Resonance occurs where reactance rises through zero.",
        g.svg(
            378,
            g.panel,
            "Measured and calculated broadside gain over the full band and reactance near the first resonance.",
            "",
            "smallband",
        )
        + raw(
            "Quantity",
            [
                series("First resonance, MHz", z[0], 0),
                series("Second resonance, MHz", z[1], 0),
                pred("Z at 950 MHz, Ω", next(r for r in hz if r["case"] == "950 MHz"), 1),
            ],
            "dense",
        ),
    )
    return group(2, "Wire antennas", "01–02", [y, d])


def insulation():
    a = entry(
        3,
        "Fully insulated dipole",
        peters,
        "Peters and Richmond measured a 203.2 mm dipole. The metal radius was 0.3175 mm. The jacket had an outer radius of 1.8542 mm and relative permittivity 2.3.",
        (
            "Bare metal control, with a 2 mm drive at the center.",
            "Same wire and drive with the specified jacket entered through LD 7.",
        ),
        "A rotationally symmetric model resolves the electric field inside the insulation.",
        raw(
            "Quantity",
            [
                pred("G at 0.41672 λ, mS", jacket[4], 2, mark="C__"),
                pred("B at 0.42909 λ, mS", jacket[28], 2, mark="C__"),
                pred("Resonance, MHz", j_zero, 0, mark="C__", prefix="≈"),
            ],
            "tight",
        )
        + note(
            "The falling zero of susceptance can be read to about 9 MHz. The overview uses all 40 readings."
        ),
    )
    b = entry(
        4,
        "Monopole with a partial dielectric sleeve",
        belgrade,
        "Popović et al. measured a 126.2 mm monopole bare and with a sleeve covering the top 100.1 mm. The sleeve radius was 5 mm and its relative permittivity was 2.1.",
        (
            "The rod and its mirror form a bare dipole in both runs.",
            "LD 7 covers the outer sections of the image dipole in the sleeved run.",
        ),
        "Round conductor with a sleeve ending 26.1 mm above the plane. All models use a 10.44 mm drive across the full dipole.",
        raw(
            "Resonance, MHz",
            [
                pred(name, r, 2, mark=m)
                for name, r, m in zip(
                    ["Bare", "Sleeved", "Frequency drop"], sl_zeros, ["", "C__", "C__"]
                )
            ],
            "tight",
        )
        + note(
            "Sampling the same bare response on the two measurement grids gives the apparent 0.09 MHz shift."
        ),
    )
    c = entry(
        5,
        "Insulated square loop",
        stearns,
        "Ohio State measured a 203.2 mm perimeter loop with the same wire and jacket as the straight dipole in experiment 03. All five readings lie between 1.37 and 1.50 GHz.",
        (
            "Bare square loop with a 2 mm drive centered on one side.",
            "Same loop with LD 7 on all four sides.",
        ),
        "A continuous round loop with a thin dielectric jacket around the four smooth bends. The same 2 mm drive acts under the insulation. The centerline perimeter stays fixed.",
        raw(
            "Quantity",
            [
                pred("G at 0.93060 λ, mS", coated[0], 2, mark="C__"),
                pred("B at 0.97117 λ, mS", coated[2], 2, mark="C__"),
                pred("Resonant perimeter / λ", coated[-1], 3, mark="C__", prefix="≈"),
            ],
            "tight",
        )
        + note(
            "The graph allows about ±0.010 in perimeter / λ. Bend and drive choices moved the Antsolve zero from 0.958 to 0.965."
        ),
    )
    return group(3, "Wire insulation", "03–05", [a, b, c])


def metals():
    ar = [diameter_row(i, " mm") for i in (0, 7)]
    a = entry(
        6,
        "Cylinder diameter and resonant height",
        pipe_url + "85",
        "At 60 MHz Brown and Woodward measured cylinder height in cm at the upper zero of reactance. The base was 13.9 mm above a 12 ft screen.",
        "A 6.35 mm pin joins a 12-segment wire of the cylinder radius over an infinite plane.",
        "Flat ends with a gap drive over a plane or a coaxial feed through a 12 ft disk in air.",
        raw("Diameter", ar, "dense", ["NEC-2", "OpenNEC", "Antsolve gap", "Coax + disk"]),
    )
    b = entry(
        7,
        "Feed impedance of a 286 mm cylinder",
        pipe_url + "87",
        "At 60 MHz the same authors varied the height of one cylinder from 0.28 to 3.33 m. A coaxial line fed the bottom plate from below the screen.",
        "A narrow pin joins a wire 45 times larger in radius. At 1.39 m the body has four segments.",
        "A disk drive spans the gap over a plane. The second model includes the coax, pin and 12 ft disk in air.",
        raw(
            "Z by height, Ω",
            [
                series(
                    f"{int(r['case'].split('A=')[1].split()[0]) * mmdeg / 1000:.2f} m",
                    vs(r) + [disk_z[i]],
                    1,
                )
                for i, r in [(4, pscan[4]), (-1, pscan[-1])]
            ],
            "dense",
            ["NEC-2", "OpenNEC", "Antsolve gap", "Coax + disk"],
        ),
    )
    c = entry(
        8,
        "Monopole on a conducting box",
        box_url,
        "Bhattacharya et al. mounted a 60 mm wire at the center of a 100 mm cube and 51.5 mm toward a corner. The table gives admittance at 1140 MHz.",
        "A wire joins a box with 11 × 11 patches per face over an infinite ground plane.",
        "A hollow tube joins the roof. The box sits on a 780 mm sheet. The drive spans 7.5 mm.",
        raw(
            "Admittance, mS",
            [pred(t, x) for t, x in zip(["Center", "Offset"], [box[2], box[10]])],
            "dense",
        ),
    )
    d = entry(
        9,
        "Dipole fed by a two-wire line",
        feed_url,
        "Iizuka and King varied the half-length at 833.33 MHz. The legs were 6.36 mm in diameter on 12.70 mm centers. Γ is the voltage reflection coefficient at the arms.",
        "Straight wires with 90° corners and a 12.70 mm bridge source below the line.",
        "Round tubes with 4.77 mm bends, varying current around each tube and a 3.50 mm drive.",
        raw(
            "Γ by half-length",
            [
                pred(str(length) + " mm", r, 3)
                for length, r in zip((57, 86, 115, 143, 172), feeder, strict=True)
            ],
            "dense",
        ),
    )
    return group(4, "Conductors and feeds", "06–09", [a, b, c, d])


def ground():
    subset = [site[0], next(x for x in site if x["case"] == "210 MHz, V, 30 m")]
    a = entry(
        10,
        "Minimum path loss in a receiver height scan",
        range_url + "14",
        "NBS fixed the transmitter at 2 m and varied receiver height in 36 scans.",
        "Dipoles over a perfect plane with 100 Ω ports. Load current gives the received power.",
        "Same geometry and ports. Two-port admittance gives the transmitted power fraction.",
        raw(
            "Minimum loss, dB",
            [
                pred(
                    x["case"].replace(", H,", ", horizontal,").replace(", V,", ", vertical,"),
                    x,
                )
                for x in subset
            ],
            "dense",
        ),
    )
    b = entry(
        11,
        "Vertical antenna with four elevated radials",
        rad_url,
        "At 7.2 MHz Severns raised a 33.5 ft vertical with its four 33 ft radials.",
        "Graded wire segments and a 100 mm drive over Sommerfeld ground.",
        "Same wires and soil, εᵣ = 30 and σ = 0.015 S/m. All three omit the unspecified coating.",
        raw(
            "Z by hub height, Ω",
            [
                pred(x["case"].split(", ")[1].replace("inches", "in"), x, mark="CCC")
                for x in vertical
            ],
            "dense",
        ),
    )
    c = entry(
        12,
        "Rod resistance above a finite metal screen",
        mann_url,
        "Mann measured 6.35 mm diameter rods on a 1.22 m square screen. Each calculation uses the measured resonant frequency and reports equivalent dipole resistance.",
        "Wire rod and a finite square wire grid. Both codes miss the 1% power check on ten grids.",
        "Open tube on a square metal sheet. All three also ran an infinite-plane comparison.",
        raw(
            "Finite square, Ω",
            [series(rods[i]["case"].split(",")[0], finite_rods[i]) for i in (0, -1)],
            "dense",
        ),
    )
    d = entry(
        13,
        "Dipoles above two calibration liquids",
        liq_url + "53",
        "SPEAG measured the feed impedance in ohms for three dipoles, each over two liquids.",
        "GN 2 uses measured permittivity and conductivity for an infinite liquid half-space.",
        "Round tubes above a 2 mm wall of assumed εᵣ = 3.7 in contact with the liquid.",
        raw(
            ["MHz", "Liquid (Z in Ω)"],
            [pred([x["case"].split()[0], x["case"].split()[-1].title()], x) for x in liquid],
            "dense left2",
        ),
    )
    return group(5, "Ground, screens and liquids", "10–13", [a, b, c, d])


def bodies():
    def level(f):
        pair = [x for x in sph if int(x["gap_mm"]) == 10 and int(x["MHz"]) == f]
        assert (pair[0]["angle"], pair[-1]["angle"]) == ("0", "180")
        vv = [
            float(pair[0][k]) - float(pair[-1][k])
            for k in [
                "measured_dB",
                "nec2_omitted_dB",
                "opennec_omitted_dB",
                "default_dB",
            ]
        ]
        if f == 8700:
            vv[0] = 14.5
        return series(
            f"{f / 1000:.2f} GHz",
            vv,
            1,
            mark="CC_",
            prefix="≥ " if f == 8700 else "",
            sign=True,
            no_rank=f == 8700,
        )

    a = entry(
        14,
        "Dipole beside a dielectric sphere",
        sph_map,
        "Rolly et al. placed the dipole feed 10 mm from a 19 mm sphere with εᵣ = 6. Each arm was 9 mm.",
        "Bare dipole with the sphere omitted.",
        "Round dipole coupled to the sphere. All omit the connector and foam support.",
        g.pic(
            "sphere-beam",
            "Patterns at 8.70 GHz and 9.74 GHz with the dipole feed 10 mm from the sphere.",
            "",
            "smallsphere",
        )
        + raw("Toward minus away, dB", [level(8700), level(9740)], "tight")
        + note(
            "The −15 dB display limit gives a lower bound at 8.70 GHz. Superscript c marks bare metal."
        ),
    )
    b = entry(
        15,
        "Wire loop with a dielectric block",
        loop_url + "25",
        "A half-loop above aluminum encloses a block. Full perimeter with image is 12.09 in.",
        "Bare wire loop. Omitting the block leaves resonance unchanged.",
        "Wire around a lossless block. In the split case, HiK fills the half by the feed.",
        raw(
            "Resonance decrease, %",
            [
                series(label, [-x for x in vs(r)], 2, mark="CC_")
                for label, r in zip(["PTFE, εᵣ = 2.1", "Eccoflo-HiK, εᵣ = 10"], block, strict=True)
            ]
            + [split_row()],
            "tight",
        ),
    )
    samples = []
    for r in cube:
        if r["receiver_deg"] == "0" and r["polarization"] == "co":
            samples.append(
                series(
                    r["incidence_deg"] + "° / " + r["rotation_deg"].replace("-", "−") + "°",
                    [
                        float(r["measured_dBsm"]),
                        None,
                        None,
                        float(r["default_kernel_dBsm"]),
                    ],
                    2,
                )
            )
    assert len(samples) == 2
    c = entry(
        16,
        "Scattering from a polyethylene cube",
        cube_url,
        "Eyraud et al. measured co-polar radar cross section at 2 GHz for a 79.9 mm cube. The table gives readings at 0° in dB relative to 1 m².",
        "Neither solver can represent the dielectric cube.",
        "A plane wave illuminates the dielectric cube, with εᵣ = 2.30 and 128 triangles per face.",
        raw("Incidence / rotation (dBsm)", samples, "tight"),
    )
    return group(6, "Finite dielectric objects", "14–16", [a, b, c])


def circular_screens():
    first = entry(
        17,
        "125 mm monopole on four copper disks",
        disks.paper,
        "Hynes and Vaughan measured the impedance of a 0.5 mm radius rod on four disks at 599.6 MHz. We used the signed cable offsets with a positive phase correction.",
        "A 15-segment rod driven at its base, connected to a square wire grid trimmed to the outline of the disk.",
        "Circular metal disk with a flush coaxial aperture. Pin and shield radii are 0.625 and 2.095 mm, with εᵣ = 2.1 in the feed.",
        disks.rod_table("dense")
        + note(
            "All impedances are in Ω. On the smallest disk, using the same wire grid in Antsolve gives 23.79 + j14.96 Ω. The circular model also changes the feed."
        ),
    )
    second = entry(
        18,
        "Monopoles of varying length and radius",
        disks.osf,
        "We recorded predictions for the remaining 14 configurations in the same chamber study before reading their analyzer traces.",
        "Same wire models, using the finer of two grids specified before scoring.",
        "Same circular screen and coaxial feed. All models use the paper’s frequency.",
        note("The measured quantity is 50 Ω reflection magnitude. All dimensions are in mm.")
        + disks.reflection_table("dense")
        + note(
            "<strong>Power check.</strong> Across these 14 cases the lossless wire grids in NEC-2 and OpenNEC radiate 79–93% of input power. The Antsolve disk model balances power within 0.001%. The lowest error in each row is bold even when the wire model fails the energy check."
        ),
    )
    return group(7, "Monopoles on circular screens", "17–18", [first, second])


def currents():
    rods = entry(
        19,
        "Current on two parallel rods",
        coupled.morita_url,
        "At 300 MHz Morita and Faflick moved a shielded loop along two rods 40 mm apart. "
        "The folded pair has a bar across the tips. Each pair has five measured heights.",
        "Thin wires mirrored in a perfect plane. Both upward currents are interpolated between segment centers.",
        "Round tubes. Both methods use a 20 mm drive in the image pair, equivalent to 1 V above the screen.",
        coupled.schematic()
        + coupled.samples()
        + note(
            "First stations shown. Errors cover all 15. The three models underestimate common current "
            "at every height. Their difference is smaller than the sensitivity to reading the graphs. "
            "The differential error is largest for Antsolve on the short open pair."
        ),
    )
    frequency = entry(
        12,
        "Rod resonance and cut length",
        mann_url,
        "The shortest and longest of Mann’s twelve rods on a 1.22 m square screen. We predict frequency, then solve for length at the measured frequency.",
        "Wire rod and connected grid. Both programs search for a rising zero of reactance.",
        "Tube on a sheet. All three use the same source width and omit the connector.",
        raw(
            "Height, mm",
            [tuning.frequency_row(tuning.specimens[i]) for i in (0, 11)],
            "dense brief-frequency",
            ["NEC-2, MHz", "OpenNEC, MHz", "Antsolve, MHz"],
        )
        + tuning.cut_table((0, 11))
        + note(
            "The 1 mm cutting tolerance can reverse the ranking. Both wire grids fail the 1% power check on ten predicted frequencies and twelve cuts. Antsolve passes all."
        ),
    )
    return group(8, "Feeder currents and rod resonance", "19 and 12", [rods, frequency])


def brief():
    return [
        overview(True),
        antennas(),
        insulation(),
        metals(),
        ground(),
        bodies(),
        circular_screens(),
        currents(),
    ]
