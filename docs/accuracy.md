# NEC-2, OpenNEC and Antsolve against measurements

**For forward gain on a wire Yagi, all three came within 0.3 dB on
average.** For an insulated dipole, leaving out the jacket put resonance
nearly 70 MHz too high. OpenNEC got closest on that antenna. Antsolve did
better on a two-wire feeder and a monopole mounted on a metal box.

The [antenna validation report (PDF, 27 pages)](Antsolve-antenna-accuracy.pdf)
compares 19 experiments. Select a row on the first page to see the apparatus,
how each solver modeled it and the predictions alongside the measurements.

The comparisons use double-precision Fortran NEC-2, OpenNEC 2.5.1
and Antsolve. Each experiment names the Antsolve model it uses, such
as a wire, a conducting surface or a body of revolution. Each program
gets the dimensions and materials its inputs can describe. When a program has to omit
a material, the **bare** calculation is an unranked control. An
extension that accepts the material, such as OpenNEC’s `LD 7`,
counts as a model of it.

## Where the extra detail pays off

These are mean absolute errors. For a complex quantity we average
the magnitude of the difference at each reading. **Bold** marks the
lowest error among comparable models, including ties at the displayed
precision. Small differences can fall within measurement uncertainty.

| Published test | NEC-2 | OpenNEC | Antsolve |
|---|---:|---:|---:|
| [Forward gain](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote688.pdf#page=17), six Yagis | **0.27 dB** | **0.27 dB** | 0.29 dB |
| [Minimum path loss](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote1089.pdf#page=14), 36 height scans | 0.56 dB | 0.56 dB | **0.50 dB** |
| [Dipoles over liquid](https://dlcdnet.asus.com/pub/ASUS/EeePAD/ME581C/Cer_CE_K015.pdf#page=53), six impedances | 12.01 Ω | 12.01 Ω | **8.20 Ω** |
| Same dipoles, change when swapping liquids | 1.14 Ω | 1.14 Ω | **1.11 Ω** |
| [Monopole on a metal box](https://doi.org/10.1109/TAP.1987.1144172), 16 admittances | 14.13 mS | 14.14 mS | **4.84 mS** |
| [Twelve rods](bond.md), twice the resistance at measured resonance, infinite plane | 13.94 Ω | 13.94 Ω | **13.46 Ω** |
| Same resistance comparison, finite square screen | 5.55 Ω | 5.56 Ω | **2.10 Ω** |

The six Yagis were measured to about [0.5 dB](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote688.pdf#page=11).
The three gain errors are too close to rank the solvers confidently.

For the [dipoles over liquid](material-interfaces.md#an-infinite-wall-in-contact-with-a-liquid),
all three solvers can model a lossy half-space. Antsolve also includes
the 2 mm tank wall, assuming a relative permittivity of 3.7. Leave it
out and Antsolve’s mean impedance error rises from 8.20 to **13.71 Ω**.
For the change between liquids, the 0.03 Ω difference in errors is
smaller than the variation between calibration dates.

For [Mann’s twelve rods](https://etheses.whiterose.ac.uk/id/eprint/21047/1/333712.pdf#page=100) the same square sheet
spans 3.61 wavelengths for the shortest rod and 0.37 wavelengths for
the longest. At the measured resonances, moving from an infinite plane
to a finite sheet improves the predicted resistance in all three models.
NEC-2 and OpenNEC use a wire grid. Antsolve uses a [continuous sheet](bond.md).
Ten of the twelve finer grids missed the 1% power check.

On the [metal box](validation.md#the-feed-on-the-metal-box), a tube
bonded to the box and driven over a 7.5 mm band gave a mean error
of 4.84 mS. A research model with a coaxial pin, a capped tip and a
finer rod mesh gave 4.41 mS. It improved the center prediction and
slightly worsened the offset prediction. The comparison leaves the
effect of the connector alone unresolved.

## What does insulation change?

[Ohio State](https://archive.org/download/DTIC_ADA124364/DTIC_ADA124364.pdf#page=43)
measured an eight-inch dipole with insulation out to nearly six times
the wire radius. NEC-2 sees the 0.635 mm metal diameter. [OpenNEC's
`LD 7`](https://github.com/maurymarkowitz/OpenNEC/blob/8ae388e305db7d1b1e2d0f4075e449e022793405/tests/ld7_insulated_test.deck)
and Antsolve's [`Jacket`](insulation.md) also take the 1.854 mm outer
radius and relative permittivity of 2.3. OpenNEC calculates the electrical
loading internally. Antsolve solves for the fields in the jacket.

<picture>
  <source media="(max-width: 720px)" srcset="figures/jacket-comparison-narrow.svg">
  <img src="figures/jacket-comparison.svg" alt="Ohio State dipole. Both insulation models follow the measured conductance peak near 620 MHz and predict too much negative susceptance just above resonance. The bare calculation peaks near 700 MHz.">
</picture>

*The dots are measured. Conductance and susceptance are the real and
imaginary parts of feed admittance. Here resonance means the downward
crossing of zero susceptance. Reading its position from the dipole
graph alone carries about 9 MHz of uncertainty.*

Across all 40 dipole readings, the mean absolute error in conductance
and susceptance was **0.58 mS with OpenNEC**, 0.73 mS with Antsolve
and 3.24 mS with bare metal. Both insulation models predict too much
negative susceptance above resonance.

For the [insulated square loop](https://www.fars.k6ya.org/docs/Stearns_K6OIK-Insulated_Wire_Models_Part_1_Lossless_Insulations-QEX-Nov_Dec_2024.pdf#page=9), Antsolve
[follows the jacket around four bends](assemblies.md#close-a-loop-of-round-wire).
Across five marked readings the mean error was **0.82 mS with Antsolve**,
1.35 mS with OpenNEC and 5.03 mS with bare metal. Both insulated models
put resonance near 0.96 wavelengths of perimeter. The graph suggests
about 0.97 with a reading uncertainty of roughly ±0.01. The admittance
readings distinguish the models better than that single crossing.

## When does a pipe stop behaving like a wire?

At 60 MHz, [Brown and Woodward](https://www.worldradiohistory.com/Archive-IRE/40s/IRE-1945-04.pdf#page=83)
varied the diameter of a vertical cylinder. For each diameter, find the
height where reactance passes through zero near the **resistance maximum**.
NEC-2 and OpenNEC agree closely with each other and follow the narrower
cylinders well. At 125 mm diameter we found no crossing in either wire
calculation. Antsolve found one about 9 cm below the measured height.

<picture>
  <source media="(max-width: 720px)" srcset="figures/cylinder-feed-narrow.svg">
  <img src="figures/cylinder-feed.svg" alt="The measured height falls from 2.28 to 1.55 m with increasing diameter. The second experiment joins a 6.35 mm feed pin to a 286 mm flat base about 14 mm above a screen.">
</picture>

On the first eight diameters NEC-2 and OpenNEC averaged **4.9 cm**
of height error. Antsolve’s flat-ended cylinder with a gap drive
averaged 7.1 cm. Resolving the [coaxial pin](coaxial-feed.md)
gave 8.0 cm over an infinite plane and 8.7 cm over the finite disk
shown on page 7 of the report.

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

## Resonance from dimensions

Give the solvers the rod diameters, heights and square sheet dimensions,
then search for zero reactance. This time the measured frequencies are
withheld from the sweep. The dimensions and results were already known
when we designed the test. Resistances follow Mann’s convention of
doubling the monopole impedance.

| Mean absolute error | NEC-2 | OpenNEC | Antsolve |
|---|---:|---:|---:|
| Resonant frequency | **0.73%** | **0.73%** | 0.83% |
| Resistance at the predicted resonance | 6.96 Ω | 6.96 Ω | **2.85 Ω** |

For the shortest rod the measurement was 886.73 MHz. The grids predicted
913.78 MHz and Antsolve gave 917.40 MHz. Antsolve’s resistance at the
measured frequency came within 0.47 Ω while reactance still missed by
16.12 Ω.

For the reverse task, cutting a rod to a target frequency, the mean
length errors were **2.11 mm** for both grids and 2.32 mm for Antsolve.
A ±1 mm allowance in the published rod lengths can reverse that ranking.
Refinement moved an individual cut by up to 2.00 mm for the grids and
0.22 mm for Antsolve.

These errors include every case. For both wire programs, the power
discrepancy exceeded 1% on **10 of 12** grids at predicted resonance
and **12 of 12** at the proposed cuts. Antsolve’s continuous sheet
stayed within 1% in all twelve cases for both tasks. See pages 25–26
of the [report](Antsolve-antenna-accuracy.pdf).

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

All three underpredict common current at every height. The difference
of 0.02 mA/V between the mean errors is too small to resolve on the
graphs. NEC-2 and OpenNEC predict the differential component more
accurately.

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

Across six patterns, mean error over the printed 15 dB range was
2.32 dB with the sphere and 4.30 dB with it omitted. At 20 mm and
8.70 GHz Antsolve put the peak on the opposite side from the
measurement. The bare antenna already had nearly as much asymmetry
as the 1.64 dB contrast measured with the sphere.

## Can a solid dielectric move resonance?

Yes. [Ohio State put a block inside a loop](https://etd.ohiolink.edu/acprod/odb_etd/ws/send_file/send?accession=osu1751460070493946&disposition=inline#page=25).
With relative permittivity 10, resonance fell **9.4%**. NEC-2 and OpenNEC
omit the block, giving zero change. Antsolve included the solid and
predicted a **9.6%** drop with a closed round conductor. The published
calculation gave about 10.9%.

With PTFE, the measured drop was 1.5% and the prediction was 2.5%.
With [two materials sharing a face](material-interfaces.md), the drop
was 6.66% in the lab and 6.39% in Antsolve. Both the loaded and empty
absolute frequencies were high.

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

1. **Feeds and contacts.** On the [two-wire feeder](validation.md#where-does-the-choice-of-model-matter),
   four of five readings missed our 0.05 reflection target. A [power check](validation.md#beyond-nec-2)
   on wire-to-box attachments found 1.5–4.8% excess radiation.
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

The December 2026 report records Git revision `3ff7284`. Run the
command on page 27 in that revision. The [build instructions](https://github.com/physicsrob/antsolve/blob/3ff7284719daa5f3be391dd0d52d8e257b1361d7/research/validation/publication/README.md)
explain how to regenerate the tables. See the
[numerical checks](validation.md) for independent calculations, power
balance and mesh sensitivity, or [how the solver works](how-it-works.md)
for the physical assumptions.
