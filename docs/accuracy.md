# NEC-2, OpenNEC and Antsolve against measurements

**For forward gain on six wire Yagis, all three programs came within
0.3 dB on average.** On the three-element Yagi their predictions for
the rear pattern depend on [one uncertain director length](#the-biggest-remaining-limitations).
For an insulated dipole, leaving out the jacket put resonance nearly
70 MHz too high. OpenNEC came closest on that antenna. Antsolve gave
smaller errors on a two-wire feeder and a monopole on a metal box.

The [antenna validation report](antenna-validation.md) compares double-precision Fortran
NEC-2, OpenNEC 2.5.1 and Antsolve. Choose any of the 19 experiments to see
the measurements and the model each program used, or download the
[27-page PDF](Antsolve-antenna-accuracy.pdf).

Antsolve uses wires, surfaces or bodies of revolution depending on the
experiment. A **bare** calculation that omits a material is an
unranked control. OpenNEC’s `LD 7` models
insulation and counts in the comparison.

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
| [Twelve rods](bond.md), twice the monopole resistance at measured resonance, infinite plane | 13.94 Ω | 13.94 Ω | **13.46 Ω** |
| Same resistance comparison, finite square screen | 5.55 Ω | 5.56 Ω | **2.10 Ω** |

The six Yagis were measured to about [0.5 dB](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote688.pdf#page=11).
The three gain errors are too close to rank the solvers confidently.
On the [range height scans](validation.md#where-does-the-choice-of-model-matter)
each program fell within the NBS allowance of ±1.47 dB on 34 of
36 scans.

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
Each wire program missed the 1% power check on ten of twelve finer
grids. [Predicting the resonance](#resonance-from-dimensions) gives
another way to compare the models.

On the [metal box](antenna-validation.md#8-monopole-on-a-conducting-box), Antsolve
used a tube bonded to the roof, a 7.5 mm drive band and a finite sheet.
The earlier wire and patch model averaged 4.37 mS of admittance error
against 4.84 mS for the bonded tube. A research model with a [coaxial pin](antenna-validation.md#monopole-on-a-box-with-a-coaxial-feed), capped tip and finer rod mesh gave 4.41 mS. Compared with the
bonded tube, it improved the center prediction and slightly worsened
the offset prediction. The comparison leaves the effect of the
connector alone unresolved.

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

Across all 40 dipole readings, the [mean absolute error](antenna-validation.md#3-fully-insulated-dipole)
in conductance
and susceptance was **0.58 mS with OpenNEC**, 0.73 mS with Antsolve
and 3.24 mS with bare metal. Both insulation models predict too much
negative susceptance above resonance. [Fitting the crossing](coated-dipole.md#what-did-the-experiment-measure)
can make that discrepancy worse.

For the [insulated square loop](https://www.fars.k6ya.org/docs/Stearns_K6OIK-Insulated_Wire_Models_Part_1_Lossless_Insulations-QEX-Nov_Dec_2024.pdf#page=9), Antsolve
[follows the jacket around four bends](assemblies.md#close-a-loop-of-round-wire).
Across [five marked readings](antenna-validation.md#5-insulated-square-loop) the mean error was **0.82 mS with Antsolve**,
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
gave [8.0 cm over an infinite plane](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/coaxial/height.md#measurements-and-predicted-heights)
and 8.7 cm on the [finite disk](antenna-validation.md#6-cylinder-diameter-and-resonant-height).

On the [widest cylinder](https://www.worldradiohistory.com/Archive-IRE/40s/IRE-1945-04.pdf#page=87)
the base itself forms a capacitor with the screen. At 1.39 m height
the authors measured **42 − j39.5 Ω**. Antsolve's [flat ends and finite
feed gap](insulation.md) gave **28 − j35 Ω**. Over [twelve heights](antenna-validation.md#feed-impedance-at-all-12-heights) its
average impedance error was about 7 Ω. It still missed a third of the
resistance at the quoted point.

A stepped wire gave 391 − j397 Ω with both NEC-2 and OpenNEC.
NEC-2's own [extended wire kernel, `EK`](https://www.nec2.org/part_3/secii.html),
gave 344 − j385 Ω. Changing the segment count moved these answers by
hundreds of ohms. We also tried closed surface patches and the real pin.
One mesh gave negative resistance, and the next changed the sign.
**We did not obtain a stable NEC-2 or OpenNEC answer for this feed.**

## Resonance from dimensions

For Mann’s twelve rods, we searched for zero reactance using the
rod and sheet dimensions. We knew the measurements when designing
the test and withheld them from the sweep.

NEC-2 and OpenNEC each averaged **0.73%** frequency error against
0.83% for Antsolve. At each model’s own resonance the wire grids
averaged 6.96 Ω of resistance error against **2.85 Ω** for Antsolve.
Mann reports twice the monopole resistance.

When cutting to a target frequency, both grids averaged **2.11 mm**
of length error against 2.32 mm for Antsolve. The published ±1 mm
length tolerance can reverse that ranking. Refinement moved a single
cut by up to 2.00 mm on the grids and 0.22 mm on the continuous sheet.

These errors include every case. For both wire programs, the power
discrepancy exceeded 1% on **10 of 12** grids at predicted resonance
and **12 of 12** at the proposed cuts. Antsolve’s continuous sheet
stayed within 1% in all twelve cases for both tasks. See the full tables of
[predicted resonances](antenna-validation.md#resonance-of-a-rod-on-a-square-screen) and
[cut lengths](antenna-validation.md#rod-cuts-for-a-target-resonance).

## Current on parallel rods

[Morita and Faflick](https://www.worldradiohistory.com/Archive-IRE/50s/IRE-1951-12.pdf#page=139)
measured three rod pairs at 300 MHz. At each height, take both
currents positive upward. Combine the [complex currents](feeder-site.md#read-the-currents-on-both-wires)
before taking magnitudes. Half the sum gives common current per rod.
Half the difference gives differential current.

All three models underpredicted common current at [all 15 samples](antenna-validation.md#19-currents-on-two-parallel-rods).
The mean errors of 0.89 mA/V for the thin wires and 0.87 mA/V for
Antsolve’s tubes are too close to rank. Just turning the simulated
pickup loop on the short open pair changed one reading from 3.48 to
6.65 mA/V. The original orientation is unknown. For [differential current](antenna-validation.md#differential-current-and-probe-response),
NEC-2 and OpenNEC each averaged **2.03 mA/V** of error
against 3.70 mA/V for Antsolve.

## Monopoles on copper disks

[Hynes and Vaughan](https://doi.org/10.1029/2024RS008068) measured
vertical rods on copper disks. We knew their study and [four 125 mm rod results](antenna-validation.md#17-125-mm-monopole-on-four-copper-disks) at 599.6 MHz. Antsolve’s [disk and coaxial aperture](coaxial-feed.md)
averaged **1.59 Ω** of impedance error against 7.81 Ω for NEC-2
and 7.82 Ω for OpenNEC with wire grids.

For [14 more configurations](antenna-validation.md#18-monopoles-of-varying-length-and-radius) we recorded predictions before opening the
[analyzer traces](https://doi.org/10.17605/OSF.IO/PKE4B). A lossless
delay on a matched 50 Ω cable preserves reflection magnitude. The mean
absolute error in that magnitude was **0.0114** for Antsolve and 0.0334
for both wire programs. The wire models came closer on the 57.5 mm rod,
where Antsolve missed by 0.0404.

The lossless grids radiated only 79–93% of accepted power in these
14 cases. The disk model balanced power within 0.001%.

## Can a nearby object reverse the beam?

[Rolly and colleagues](https://www.nature.com/articles/srep03063#Fig3)
placed a 19 mm dielectric sphere beside a dipole. With 10 mm between the
feed center and the sphere surface, the beam pointed **toward the sphere
at 8.70 GHz and away at 9.74 GHz**. Antsolve predicted the reversal.
NEC-2 and OpenNEC omit the sphere. Their bare dipole models radiate
equally in the two directions.

<picture>
  <source media="(max-width: 720px)" srcset="figures/sphere-beam-narrow.svg">
  <img src="figures/sphere-beam.svg" alt="The two strongest lobes point in opposite directions. Antsolve gives much higher side lobes than measured at 8.70 GHz. The bare dipole stays symmetric.">
</picture>

*Dots follow the published polar plots. The paper describes the radius
as field magnitude. We read it as a fraction of peak power. At
[38 points shared with the paper’s dB plots](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/expanded/sphere.md#what-does-the-radius-mean),
that interpretation agreed with the measured levels to 0.41 dB on
average. Reading the radius as field magnitude gave 3.30 dB.*

We used the dB plots directly for the six patterns. Over the visible
15 dB range the mean error was 2.32 dB with the sphere and 4.30 dB
with it omitted. See [how the polar plots were read](antenna-validation.md#reading-the-polar-plots).
At 20 mm and 8.70 GHz, Antsolve predicted a stronger signal away from
the sphere. The measured signal toward it was 1.64 dB stronger, just
0.14 dB more contrast than the real bare antenna showed. That small
difference falls within the precision of the plot.

## Can a solid dielectric move resonance?

Yes. [Ohio State put a block inside a loop](https://etd.ohiolink.edu/acprod/odb_etd/ws/send_file/send?accession=osu1751460070493946&disposition=inline#page=25).
With relative permittivity 10, the [resonant frequency](antenna-validation.md#15-wire-loop-with-a-dielectric-block) fell **9.4%**. NEC-2 and OpenNEC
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
and no antenna. For the original polarization, [mean scattering errors](antenna-validation.md#16-scattering-from-a-polyethylene-cube) were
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
   installation still lacks a measurement. The [14-element Yagi with an offset mast](yagi.md#rear-rejection-with-an-offset-mast)
   is also a simulation. The NBS range tests used different antennas.

## Reproduce the comparison

The December 2026 report records Git revision `3ff7284`. Run the
[report command](antenna-validation.md#reproduce-the-tables) in that revision. The [build instructions](https://github.com/physicsrob/antsolve/blob/3ff7284719daa5f3be391dd0d52d8e257b1361d7/research/validation/publication/README.md)
explain how to regenerate the tables. See the
[numerical checks](validation.md) for independent calculations, power
balance and mesh sensitivity, or [how the solver works](how-it-works.md)
for the physical assumptions.
