# NEC-2, OpenNEC and Antsolve against measurements

**For forward gain on a wire Yagi, all three came within 0.3 dB on
average.** For an insulated dipole, leaving out the jacket put resonance
nearly 70 MHz too high. OpenNEC got closest on that antenna. Antsolve did
better on a two-wire feeder and a monopole mounted on a metal box.

The [antenna validation report (PDF, 27 pages)](Antsolve-antenna-accuracy.pdf)
compares 19 experiments. Select a row on the first page to see the apparatus,
how each solver modeled it and the predictions alongside the measurements.

We ran the original double-precision Fortran **NEC-2**, **OpenNEC 2.5.1**
and **Antsolve** with its default solver on reconstructions of published
experiments. We gave each program the physical dimensions and materials it
accepts. When a program cannot represent an object, a **bare** result
shows what happens if you omit it and leave the metal unchanged.

## What does insulation change?

[Ohio State](https://archive.org/download/DTIC_ADA124364/DTIC_ADA124364.pdf#page=43)
measured an eight-inch dipole with insulation out to nearly six times
the wire radius. NEC-2 sees the 0.635 mm metal diameter. [OpenNEC's
`LD 7`](https://github.com/maurymarkowitz/OpenNEC/blob/8ae388e305db7d1b1e2d0f4075e449e022793405/tests/ld7_insulated_test.deck)
and Antsolve's [`Jacket`](insulation.md) also take the 1.854 mm outer
radius and relative permittivity of 2.3. OpenNEC calculates the electrical
loading internally. Antsolve solves for the fields in the jacket.

Compare the **dipole's resonant frequency**, the **drop** in resonance
when a [rod gets a partial sleeve](https://archive.org/download/radioelectronice00unse_6/radioelectronice00unse_6.pdf#page=46)
and the [square loop's perimeter](https://www.fars.k6ya.org/docs/Stearns_K6OIK-Insulated_Wire_Models_Part_1_Lossless_Insulations-QEX-Nov_Dec_2024.pdf#page=9)
in wavelengths at resonance.

| | Dipole | Sleeve | Loop |
|---|---:|---:|---:|
| Measured | ≈633 MHz | ≈18 MHz | ≈0.97 |
| NEC-2, bare | 702 MHz | ≈0 MHz | 1.11 |
| OpenNEC | 630 MHz | 11 MHz | 0.96 |
| Antsolve | 624 MHz | 20 MHz | ≈0.96 |

For the square loop, Antsolve closes a [round conductor](assemblies.md#close-a-loop-of-round-wire)
and follows the jacket around four bends. At the five marked frequencies,
the mean absolute error in the measured component of admittance was
**0.82 mS** with Antsolve, 1.35 mS with OpenNEC and 5.03 mS with the
insulation omitted in NEC-2. The same round Antsolve loop stripped bare
gave 5.00 mS. Both insulated models predict a lower resonance than the
near-zero dot suggests. Reading that dot alone carries about ±0.01 in
perimeter divided by wavelength. Varying the bend radius from 1.5 to
3 times the jacket radius moved the Antsolve zero from 0.965 to 0.958.
Increasing the drive width from 1 to 4 mm moved it from 0.963 to
0.960. The nominal result of 0.962 is just inside the reading allowance.
At the last two markers the predicted susceptance was still too
negative even at the closest of three samples across that allowance.

<picture>
  <source media="(max-width: 720px)" srcset="figures/jacket-comparison-narrow.svg">
  <img src="figures/jacket-comparison.svg" alt="Ohio State dipole. Both insulation models follow the measured conductance peak near 620 MHz and predict too much negative susceptance just above resonance. The bare calculation peaks near 700 MHz.">
</picture>

*The dots are measured. Conductance and susceptance are the real and
imaginary parts of feed admittance. Here resonance means the downward
crossing of zero susceptance. Reading its position from the dipole
graph alone carries about 9 MHz of uncertainty.*

Across **all 40 dipole readings**, including those outside the plot, mean
absolute differences were 3.24 mS with the jacket omitted, 0.58 mS with
OpenNEC and 0.73 mS with Antsolve. Coarser wire segments raised OpenNEC's
error to 0.80 mS. Both insulation models predict too much negative
susceptance above resonance. The [published NEC-4.2 calculation](https://www.fars.k6ya.org/docs/Stearns_K6OIK-Insulated_Wire_Models_Part_1_Lossless_Insulations-QEX-Nov_Dec_2024.pdf#page=9)
shows the same tendency.

For a straight rod, Antsolve can solve the full cross section. Its
[general model for bent wires](assemblies.md#put-insulation-on-a-round-conductor)
requires electrically thin insulation. On the original 29 low-frequency
points, both Antsolve models averaged 0.94 mS error and OpenNEC 0.71 mS.
At the other 11 frequencies, the extended jacket model and the straight
dipole solver differ by at most 0.00032 mS in complex admittance.

The Belgrade team measured the same rod bare and with its upper 100 mm
sleeved. The nearest points straddle resonance about 50 MHz apart.
We sampled each prediction there and joined the dots just as we did for
the measurements. On a dense sweep the predicted drops are **16.5 MHz
for OpenNEC and 27.6 MHz for Antsolve**. The sparse measurements cannot
settle which dense prediction is closer.

## When does a pipe stop behaving like a wire?

At 60 MHz, [Brown and Woodward](https://www.worldradiohistory.com/Archive-IRE/40s/IRE-1945-04.pdf#page=83)
varied the diameter of a vertical cylinder. For each diameter, find the
height where reactance passes through zero near the **resistance maximum**.
NEC-2 and OpenNEC agree closely with each other and follow the narrower
cylinders well. At 125 mm diameter we found no crossing in either wire
calculation. Antsolve found one about 9 cm below the measured height.

On the first eight diameters, both wire programs came within **4.9 cm**
on average. Antsolve's flat-ended cylinder with a gap drive averaged
7.1 cm. Replacing that drive with the [coaxial pin](coaxial-feed.md)
gave 8.0 cm over an infinite plane and 8.7 cm on a disk. The disk has air
underneath it. The authors laid their wire screen on soil. A shift in
the measurement plane alone cannot explain all the differences. For
the thinnest rod, putting the disk model's reactance zero at the
measured height by varying the line length would require a resistance
of 1,377 Ω. The entire [measured curve](https://www.worldradiohistory.com/Archive-IRE/40s/IRE-1945-04.pdf#page=84)
peaks at about 980 Ω.

<picture>
  <source media="(max-width: 720px)" srcset="figures/cylinder-feed-narrow.svg">
  <img src="figures/cylinder-feed.svg" alt="The measured height falls from 2.28 to 1.55 m with increasing diameter. The second experiment joins a 6.35 mm feed pin to a 286 mm flat base about 14 mm above a screen.">
</picture>

On the [widest cylinder](https://www.worldradiohistory.com/Archive-IRE/40s/IRE-1945-04.pdf#page=87)
the base itself forms a capacitor with the screen. At 1.39 m height
the authors measured **42 − j39.5 Ω**. Antsolve's [flat ends and finite
feed gap](insulation.md) gave **28 − j35 Ω**. Over twelve heights its
average impedance error was about 7 Ω. It still missed a third of the
resistance at the quoted point.

A stepped wire gave 391 − j397 Ω with both NEC-2 and OpenNEC.
NEC-2's own [extended wire kernel, `EK`](https://www.nec2.org/part_3/secii.html),
gave 344 − j385 Ω. Changing the segment count moved these answers by
hundreds of ohms. We also tried closed surface patches and the real pin.
One mesh gave negative resistance, and the next changed the sign.
**We did not obtain a stable NEC-2 or OpenNEC answer for this feed.**

## Where the extra detail pays off

NEC-2 solves for current along wires and on closed metal surfaces. It can
include real ground, conductor loss, loads and networks. Antsolve
[integrates the field along the wire](how-it-works.md), resolves the
current spreading out from a contact, and can let current crowd toward
one side of a [round tube](assemblies.md).

These are **mean absolute errors**. For a complex quantity we average
the magnitude of the difference at each measurement. Smaller is better.

| Published test | NEC-2 | OpenNEC | Antsolve |
|---|---:|---:|---:|
| [Forward gain](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote688.pdf#page=17), six Yagis | **0.27 dB** | **0.27 dB** | 0.29 dB |
| [Minimum path loss](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote1089.pdf#page=14), 36 height scans | 0.56 dB | 0.56 dB | **0.50 dB** |
| [7.2 MHz vertical](https://www.antennasbyn6lf.com/ARRL_articles/QEX%20Mar-Apr%202009%20Ground%20systems%20part-3.pdf#page=2), three radial heights, all bare | 3.68 Ω | 3.68 Ω | 2.23 Ω |
| [Dipoles over liquid](https://dlcdnet.asus.com/pub/ASUS/EeePAD/ME581C/Cer_CE_K015.pdf#page=53), six impedances | 12.01 Ω | 12.01 Ω | **8.20 Ω** |
| Same dipoles, change when swapping liquids | 1.14 Ω | 1.14 Ω | **1.11 Ω** |
| [Monopole on a metal box](https://doi.org/10.1109/TAP.1987.1144172), 16 admittances | 14.13 mS | 14.14 mS | **4.84 mS** |
| [Twelve rods](bond.md), infinite plane | 13.94 Ω | 13.94 Ω | **13.46 Ω** |
| Same rods, finite square screen | 5.55 Ω | 5.56 Ω | **2.10 Ω** |

The gain differences are well inside the [NBS estimate of 0.5 dB](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote688.pdf#page=11).
The measured vertical had insulated radials. All three calculations
omit the unspecified jacket, so the row is an unranked control.
With four radials resting on the ground, the measured impedance was
137 + j14.9 Ω. A separate research calculation assuming a 0.5 mm
jacket with relative permittivity 2.3 touching flat soil gave
79 + j6 Ω. Ground contact remains unresolved.

In the [tank experiment](material-interfaces.md#an-infinite-wall-in-contact-with-a-liquid) all three
solvers model a lossy dielectric half-space. Antsolve also includes the
2 mm tank wall, assuming relative permittivity 3.7. Without it the same
tubes average 13.71 Ω error. Even with the wall the 2450 MHz errors
exceed 14 Ω. The difference of 0.03 Ω between the liquid-change scores
is much smaller than the differences between calibration dates.

On the [metal box](validation.md#where-does-the-choice-of-model-matter), the two
published NEC-5 calculations averaged 7.80 and 6.26 mS. Antsolve's
original wire and patch model averaged 4.37 mS. Resolving the tube
rim and the finite ground sheet reduced the error at the offset
mounting from 2.01 to 1.53 mS, but raised it at the center from
6.73 to 8.16 mS. Each location contributes eight readings.

A separate [feed study](validation.md#the-feed-on-the-metal-box)
continued the pin through the roof into a 50 Ω air line, refined the
mesh and closed the tube tip. It averaged **4.41 mS**, split between
7.10 at the center and 1.72 off center. The original connector
dimensions are unknown. With the outer mesh held fixed, the line alone
moved the center susceptance at 1140 MHz from 11.06 to 12.18 mS.
The measurement was zero.

[Mann's twelve rods](https://etheses.whiterose.ac.uk/id/eprint/21047/1/333712.pdf#page=100)
were mounted over the same 1.22 m square sheet. We supplied the measured
resonance frequency of each rod and compared the resistance, doubled
as in the paper. The sheet spans 3.61 wavelengths for the shortest rod
and just 0.37 wavelengths for the longest.

All three programs first used an image dipole to represent an
infinite plane. We then used a connected square grid in NEC-2 and
OpenNEC and a continuous sheet in Antsolve. The finite models keep the
same rod height, screen size and drive width. The wire grids gave
the closer resistance at 74 and 192 mm. The sheet was closer for
the other ten rods. At the measured resonances the mean absolute
reactance was **4.53 Ω** for both grids and 5.39 Ω for the sheet.
Each wire program missed the 1% power check on ten of twelve finer
grids. Refinement moved nine complex impedances by more than 1 Ω.

| Antsolve model | Six shortest rods | Four longest rods | All twelve |
|---|---:|---:|---:|
| Infinite plane, image dipole | 2.28 Ω | 33.09 Ω | 13.46 Ω |
| Equal-area disk, [coaxial feed](coaxial-feed.md) | 7.34 Ω | **3.88 Ω** | 5.99 Ω |
| Square sheet, [connected tube](bond.md) | **1.02 Ω** | 4.31 Ω | **2.10 Ω** |

The square gave a closer resistance than the image dipole on eleven rods.
The square uses an ideal voltage band. The disk resolves a coaxial
opening, so the two finite models also differ at the feed.

On [two closely spaced brass tubes](https://nvlpubs.nist.gov/nistpubs/jres/66D/jresv66Dn6p775_A1b.pdf#page=3)
feeding a dipole, the RMS error in the complex voltage reflection
coefficient was 0.147 with either wire program and 0.089 with Antsolve's
tubes. Keeping the bends and tubes identical but restricting current
to be uniform around each tube raised Antsolve's error to 0.117.

## Resonance from dimensions

For the same twelve rods we then gave the solvers only the dimensions.
Each one searched for the frequency where reactance crosses from
negative to positive. The models use the finite square and the same
drive widths as above. We chose the mesh sizes from the nominal heights
and held them fixed during each sweep. We already knew the published
results when we designed this test.

| Mean absolute error | NEC-2 | OpenNEC | Antsolve |
|---|---:|---:|---:|
| Resonant frequency | **0.73%** | **0.73%** | 0.83% |
| Resistance at the predicted resonance | 6.96 Ω | 6.96 Ω | **2.85 Ω** |

All predictions count. On four rods, refining either wire grid moved
the predicted frequency more than 0.25%. On ten rods, radiated power
differed from accepted power by more than 1% at the predicted resonance.
Antsolve passed both checks on every rod. The smaller mean frequency
error for the grids is comparable with the mesh shift on some rods.

The **74 mm rod** has the largest frequency error. Measured resonance
was 886.73 MHz. Both grids predicted 913.78 MHz and Antsolve predicted
917.40 MHz. At 886.73 MHz, Antsolve already gets the resistance within
0.47 Ω, but it gives −16.12 Ω of reactance where the measurement gives
zero. As above, all values are twice the monopole impedance.

## Cut length for a given frequency

Give each solver the measured resonance as a target. How long would
it make the rod if we left the square sheet, the diameter and the
width of the drive unchanged? We solved again at each proposed cut.

| Error against the nominal cut | NEC-2 | OpenNEC | Antsolve |
|---|---:|---:|---:|
| Mean absolute error | **2.11 mm** | **2.11 mm** | 2.32 mm |
| Largest absolute error | 9.21 mm | 9.21 mm | **7.35 mm** |
| Cuts outside the 1 mm tolerance | **7 of 12** | **7 of 12** | 11 of 12 |

The published lengths are nominal. We allowed each physical rod to
differ by up to 1 mm, using the same length for every solver. Within
those bounds Antsolve's mean absolute error can be **0.27 mm smaller to
0.33 mm larger** than either grid's. Mesh refinement moved a proposed
cut by as much as 2.00 mm for the grids and 0.22 mm for Antsolve. Both
wire grids missed the 1% power check on all twelve cuts. Antsolve passed
all twelve.

For the shortest rod at 886.73 MHz we can lengthen the rod to cancel the
reactance, or keep the original height and vary the connector. The
research calculation resolves the center pin and outer conductor
of an air line through the sheet.

| Antsolve at 886.73 MHz | Resistance | Reactance |
|---|---:|---:|
| Measured, 74 mm rod | 64.30 Ω | 0 Ω |
| Voltage band, 74 mm rod | 63.83 Ω | −16.12 Ω |
| Voltage band, lengthened to 76.84 mm | 72.01 Ω | 0.00 Ω |
| Flush coax, full-radius pin | 63.41 Ω | −16.41 Ω |
| Narrow pin exposed for 3.175 mm | 63.08 Ω | −7.83 Ω |
| Narrow pin exposed for 6.350 mm | 64.47 Ω | +2.92 Ω |

The proposed cut exceeds the reported 1 mm tolerance and increases
the resistance error to 7.71 Ω. All three coax models keep the tip
at 74 mm. With the narrower pin, the reactance changes sign between
two plausible shoulder heights. Refining the mesh around the higher
shoulder changes impedance by only 0.006 Ω. The pin dimensions are
unknown, so we keep the original predictions in the comparison.

## Current on parallel rods

[Morita and Faflick](https://www.worldradiohistory.com/Archive-IRE/50s/IRE-1951-12.pdf#page=139)
measured magnitude and phase on pairs of rods at 300 MHz. One rod was
driven and the other grounded. They tested 250 and 500 mm rods with
open ends and a 250 mm pair joined across the tips. Each pair had
40 mm spacing. We read five heights per pair and took both currents
positive upward. The common current per rod is half the complex sum.
The differential current is half the difference.

NEC-2 and OpenNEC used thin wires. Antsolve integrated the current
around each smooth tube. All models used an image in a perfect plane
and a 20 mm source in the complete image pair, giving 1 V above the
plane. The table compares the magnitudes after combining the currents.

| Mean absolute error at 15 heights | NEC-2 | OpenNEC | Antsolve |
|---|---:|---:|---:|
| Common per rod, mA/V | 0.89 | 0.89 | **0.87** |
| Differential, mA/V | **2.03** | **2.03** | 3.70 |

All three models underestimate common current at every height. The
0.02 mA/V difference between their mean errors is too small to
distinguish on these graphs. At 39.8 mm on the short open pair the
published traces give 6.77 mA/V. Antsolve gives 4.99 mA/V. A separate
calculation using a finer mesh and a [small magnetic pickup](https://www.worldradiohistory.com/Archive-IRE/50s/IRE-1950-08.pdf#page=84)
gives 3.48 to 6.65 mA/V as the pickup turns away from the other
rod. Its original orientation is unknown.

Most of Antsolve's differential error comes from the short open pair.
Antsolve predicts a lower input impedance magnitude, 17.08 Ω against
21.8 Ω measured. At that same first height it predicts 55.70 mA/V
against 41.95 measured. As fractions of their respective input currents
the results are 0.952 and 0.915. Turning the pickup does little to
change the differential result. These were bare rods. The
[insulated line beside a wall](ladder-fed-doublet.md) has separate
numerical checks.

## Monopoles on copper disks

[Hynes and Vaughan](https://doi.org/10.1029/2024RS008068) mounted
vertical rods on copper disks and measured reflection in an anechoic
chamber. We knew four 125 mm measurements and the published study.
For the other 14 configurations we recorded predictions from all three
programs before opening the [analyzer traces](https://doi.org/10.17605/OSF.IO/PKE4B).
We used reflection magnitude because a lossless delay on a matched
cable preserves it.

| Mean absolute error | NEC-2 | OpenNEC | Antsolve |
|---|---:|---:|---:|
| Impedance, four previously studied disks at 599.6 MHz | 7.81 Ω | 7.82 Ω | **1.59 Ω** |
| 50 Ω reflection magnitude, 14 further configurations | 0.0334 | 0.0334 | **0.0114** |

The wire programs used a 15-segment rod and a connected grid in place
of the disk. Antsolve modeled the [circular plate and coaxial aperture](coaxial-feed.md)
together. On the 14 cases, the lossless wire grids radiated just
79–93% of accepted power. Antsolve's disk model balanced power within
0.001%. Its largest reflection error was 0.0404 on the 57.5 mm rod,
where the wire models came closer.

We also gave Antsolve's wire solver the same 319-segment wire model as
NEC-2 for the 125 mm rod on a 100 mm radius disk. Integrated radiation
accounted for 99.996% of accepted power with Antsolve and 92.81% with
NEC-2. Reactance was still 4.01 Ω high with Antsolve under the assumed
cable correction. Energy balance is a useful calculation check. The
measurement also tests the physical approximation.

## Can a nearby object reverse the beam?

[Rolly and colleagues](https://www.nature.com/articles/srep03063#Fig3)
placed a 19 mm dielectric sphere beside a dipole. With 10 mm between the
feed center and the sphere surface, the beam pointed **toward the sphere
at 8.70 GHz and away at 9.74 GHz**. Antsolve predicted the reversal.
NEC-2 and OpenNEC lack an input for a separate dielectric body. Without
it the dipole radiates equally in the two directions.

<picture>
  <source media="(max-width: 720px)" srcset="figures/sphere-beam-narrow.svg">
  <img src="figures/sphere-beam.svg" alt="The two strongest lobes point in opposite directions. Antsolve gives much higher side lobes than measured at 8.70 GHz. The bare dipole stays symmetric.">
</picture>

*Dots follow the published polar plots. The [scale check](validation.md#how-we-read-the-sphere-pattern)
uses the paper's separate dB plots to interpret the radius as relative
power. Each pattern has its own peak.*

At three spacings and two frequencies, the mean pattern error over the
[printed 15 dB range](https://arxiv.org/pdf/1309.6286#page=5) was
**4.3 dB with the sphere omitted, 2.3 dB with Antsolve** and 2.3 dB with
the authors' calculation. At 20 mm and 8.70 GHz, both sphere models
favored the side opposite to the measured maximum. The measured contrast
was +1.64 dB with the sphere and already +1.50 dB on the printed
bare-antenna pattern. The plots cannot settle the sign of that small
difference. The wire radius and feed are estimates. The
largest sensitivity we found was to the material itself. At the upper
end of the stated permittivity range, Antsolve's 8.70 GHz peak at 10 mm
moved 62° off axis.

## Can a solid dielectric move resonance?

Yes. [Ohio State put a block inside a loop](https://etd.ohiolink.edu/acprod/odb_etd/ws/send_file/send?accession=osu1751460070493946&disposition=inline#page=25).
With relative permittivity 10, resonance fell **9.4%**. NEC-2 and OpenNEC
omit the block, giving zero change. Antsolve included the solid and
predicted a **9.6%** drop with a closed round conductor. The published
calculation gave about 10.9%.

The earlier flat-strip approximation predicted a 9.5% drop. Near
resonance the measured conductance was 23.5 mS. The round wire gave
28.1 mS and the strip gave 28.9 mS. The change in cross section explains
only part of that error. With PTFE the measured drop was 1.5% and the
round wire gave 2.5%.

The [two-material specimen](https://etd.ohiolink.edu/acprod/odb_etd/ws/send_file/send?accession=osu1751460070493946&disposition=inline#page=27)
puts PTFE on one side and the higher-permittivity material on the
feed side. The measured resonance fell **6.66%** and Antsolve predicted
**6.39%**. Both the empty and loaded predictions are high in absolute
frequency. At the measured zero, Antsolve still gives +5.09 mS of
susceptance. The [shared boundary](material-interfaces.md) lets fields
pass between the materials without adding an artificial gap.

[Eyraud and colleagues](https://www.fresnel.fr/perso/chaumet/articlepdf/Eyraud_RS_08.pdf#page=6)
isolated the material by illuminating a 79.9 mm polyethylene cube. We
tested Antsolve's dielectric solver directly, with the measured permittivity
and no antenna. For the original polarization, mean scattering errors were
0.65 and 0.92 dB at two angles of incidence.

<picture>
  <source media="(max-width: 720px)" srcset="figures/cube-scattering-narrow.svg">
  <img src="figures/cube-scattering.svg" alt="Measured and calculated scattering agree closely face-on. With tilted illumination the cross-polarized minimum is measured about ten degrees away from the predicted null.">
</picture>

*Triangles mark values below the published graph. In the perpendicular
polarization the measured minimum moved about 10° from the symmetry
direction. At that direction the discrepancy exceeds 18 dB.*

## The biggest remaining limitations

1. **Feeds and contacts.** Four of the five feeder readings still missed
   our 0.05 reflection target. A [power check](validation.md#beyond-nec-2)
   on the original wire-to-box junction found up to 4.7% excess radiation.
   A [shared surface mesh](bond.md) lets us check the current through
   the seam, but the actual voltage distribution still matters.
2. **Asymmetry and dimensions.** On the three-element Yagi, [NBS Table 1](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote688.pdf#page=17)
   gives a 0.424λ director. [Figure 9](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote688.pdf#page=19)
   gives about 0.442λ. Changing that one dimension moves Antsolve's
   front-to-back ratio from 14.94 to 9.07 dB against 8 dB measured.
   All three solvers recover the measured trend with the figure length.
   Which length was built remains unknown.
3. **Surroundings.** We can solve a [finite screen](bond.md) or a
   [material interface](material-interfaces.md). Both require dimensions
   and material properties that a calibration certificate may omit.
   We can [model an insulated
   feeder beside a wall over soil](insulated-doublet.md). The complete
   installation still lacks a measurement.

## Reproduce the comparison

The December 2026 report records results at Git revision `3ff7284`.
Use that revision for the command on page 27. The
[report build instructions](https://github.com/physicsrob/antsolve/blob/3ff7284719daa5f3be391dd0d52d8e257b1361d7/research/validation/publication/README.md)
explain how to regenerate the tables from the recorded calculations.
See [measurements and numerical controls](validation.md#how-close-is-the-prediction-to-a-real-antenna)
for the evidence behind the comparisons.
· [How the solvers work](how-it-works.md)
· [Run in NEC-2 compatibility mode](solver-interface.md#change-one-choice)
