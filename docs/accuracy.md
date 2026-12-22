# NEC-2, OpenNEC and Modern against measurements

**For forward gain on a wire Yagi, all three came within 0.3 dB on
average.** For an insulated dipole, leaving out the jacket put resonance
nearly 70 MHz too high. OpenNEC got closest on that antenna. Modern did
better on a two-wire feeder and a monopole mounted on a metal box.

We ran the original double-precision Fortran **NEC-2**, **OpenNEC 2.5.1**
and **Modern**, NEC-Neo's default solver, on reconstructions of published
experiments. We gave each program the physical dimensions and materials it
accepts. When a program cannot represent an object, a **bare** result
shows what happens if you omit it and leave the metal unchanged.

## What does insulation change?

[Ohio State](https://archive.org/download/DTIC_ADA124364/DTIC_ADA124364.pdf#page=43)
measured an eight-inch dipole with insulation out to nearly six times
the wire radius. NEC-2 sees the 0.635 mm metal diameter. [OpenNEC's
`LD 7`](https://github.com/maurymarkowitz/OpenNEC/blob/8ae388e305db7d1b1e2d0f4075e449e022793405/tests/ld7_insulated_test.deck)
and Modern's [`Jacket`](insulation.md) also take the 1.854 mm outer
radius and relative permittivity of 2.3. OpenNEC calculates the electrical
loading internally. Modern solves for the fields in the jacket.

Compare the **dipole's resonant frequency**, the **drop** in resonance
when a [rod gets a partial sleeve](https://archive.org/download/radioelectronice00unse_6/radioelectronice00unse_6.pdf#page=46)
and the [square loop's perimeter](https://www.fars.k6ya.org/docs/Stearns_K6OIK-Insulated_Wire_Models_Part_1_Lossless_Insulations-QEX-Nov_Dec_2024.pdf#page=9)
in wavelengths at resonance.

| | Dipole | Sleeve | Loop |
|---|---:|---:|---:|
| Measured | ≈633 MHz | ≈18 MHz | ≈0.97 |
| NEC-2, bare | 702 MHz | ≈0 MHz | 1.11 |
| OpenNEC | 630 MHz | 11 MHz | 0.96 |
| Modern | 624 MHz | 20 MHz | — |

Modern cannot yet model the closed loop of insulated round wire.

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
OpenNEC and 0.73 mS with Modern. Coarser wire segments raised OpenNEC's
error to 0.80 mS. Both insulation models predict too much negative
susceptance above resonance. The [published NEC-4.2 calculation](https://www.fars.k6ya.org/docs/Stearns_K6OIK-Insulated_Wire_Models_Part_1_Lossless_Insulations-QEX-Nov_Dec_2024.pdf#page=9)
shows the same tendency.

For a straight rod, Modern can solve the full cross section. Its
[general model for bent wires](assemblies.md#put-insulation-on-a-round-conductor)
requires electrically thin insulation. On the 29 readings within that
limit, both Modern models averaged 0.94 mS error and OpenNEC 0.71 mS.

The Belgrade team measured the same rod bare and with its upper 100 mm
sleeved. The nearest points straddle resonance about 50 MHz apart.
We sampled each prediction there and joined the dots just as we did for
the measurements. On a dense sweep the predicted drops are **16.5 MHz
for OpenNEC and 27.6 MHz for Modern**. The sparse measurements cannot
settle which dense prediction is closer.

## When does a pipe stop behaving like a wire?

At 60 MHz, [Brown and Woodward](https://www.worldradiohistory.com/Archive-IRE/40s/IRE-1945-04.pdf#page=83)
varied the diameter of a vertical cylinder. For each diameter, find the
height where reactance passes through zero near the **resistance maximum**.
NEC-2 and OpenNEC agree closely with each other and follow the narrower
cylinders well. At 125 mm diameter we found no crossing in either wire
calculation. Modern found one about 9 cm below the measured height.

<picture>
  <source media="(max-width: 720px)" srcset="figures/cylinder-feed-narrow.svg">
  <img src="figures/cylinder-feed.svg" alt="The measured height falls from 2.28 to 1.55 m with increasing diameter. The second experiment joins a 6.35 mm feed pin to a 286 mm flat base about 14 mm above a screen.">
</picture>

On the [widest cylinder](https://www.worldradiohistory.com/Archive-IRE/40s/IRE-1945-04.pdf#page=87)
the base itself forms a capacitor with the screen. At 1.39 m height
the authors measured **42 − j39.5 Ω**. Modern's [flat ends and finite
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
include real ground, conductor loss, loads and networks. Modern
[integrates the field along the wire](how-it-works.md), resolves the
current spreading out from a contact, and can let current crowd toward
one side of a [round tube](assemblies.md).

These are **mean absolute errors**. For a complex quantity we average
the magnitude of the difference at each measurement. Smaller is better.

| Published test | NEC-2 | OpenNEC | Modern |
|---|---:|---:|---:|
| [Forward gain](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote688.pdf#page=17), six Yagis | 0.27 dB | 0.27 dB | 0.29 dB |
| [Minimum path loss](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote1089.pdf#page=14), 36 height scans | 0.56 dB | 0.56 dB | 0.50 dB |
| [7.2 MHz vertical](https://www.antennasbyn6lf.com/ARRL_articles/QEX%20Mar-Apr%202009%20Ground%20systems%20part-3.pdf#page=2), three radial heights | 3.68 Ω | 3.68 Ω | 2.23 Ω |
| [Dipoles over liquid](https://dlcdnet.asus.com/pub/ASUS/EeePAD/ME581C/Cer_CE_K015.pdf#page=53), six impedances | 12.01 Ω | 12.01 Ω | 13.75 Ω |
| Same dipoles, change when swapping liquids | 1.14 Ω | 1.14 Ω | 1.37 Ω |
| [Monopole on a metal box](https://doi.org/10.1109/TAP.1987.1144172), 16 admittances | ≈14.1 mS | ≈14.1 mS | ≈4.4 mS |

The gain differences are well inside the [NBS estimate of 0.5 dB](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote688.pdf#page=11).
The metal box gives a clearer separation. The two published NEC-5 meshes
gave about 7.8 and 6.3 mS error on the same readings. The [feed and mesh
choices](validation.md#how-close-is-the-prediction-to-a-real-antenna)
matter to that comparison.

On [two closely spaced brass tubes](https://nvlpubs.nist.gov/nistpubs/jres/66D/jresv66Dn6p775_A1b.pdf#page=3)
feeding a dipole, the RMS error in the complex voltage reflection
coefficient was 0.147 with either wire program and 0.089 with Modern's
tubes. Keeping the bends and tubes identical but restricting current
to be uniform around each tube raised Modern's error to 0.117.

## Can a nearby object reverse the beam?

[Rolly and colleagues](https://www.nature.com/articles/srep03063#Fig3)
placed a 19 mm dielectric sphere beside a dipole. With 10 mm between the
feed center and the sphere surface, the beam pointed **toward the sphere
at 8.70 GHz and away at 9.74 GHz**. Modern predicted the reversal.
NEC-2 and OpenNEC lack an input for a separate dielectric body. Without
it the dipole radiates equally in the two directions.

<picture>
  <source media="(max-width: 720px)" srcset="figures/sphere-beam-narrow.svg">
  <img src="figures/sphere-beam.svg" alt="The two strongest lobes point in opposite directions. Modern gives much higher side lobes than measured at 8.70 GHz. The bare dipole stays symmetric.">
</picture>

*Dots follow the published polar plots. The [scale check](validation.md#how-we-read-the-sphere-pattern)
uses the paper's separate dB plots to interpret the radius as relative
power. Each pattern has its own peak.*

At three spacings and two frequencies, the mean pattern error over the
[printed 15 dB range](https://arxiv.org/pdf/1309.6286#page=5) was
**4.3 dB with the sphere omitted, 2.3 dB with Modern** and 2.3 dB with
the authors' calculation. At 20 mm and 8.70 GHz, both sphere models
favored the wrong side. The wire radius and feed are estimates. The
largest sensitivity we found was to the material itself. At the upper
end of the stated permittivity range, Modern's 8.70 GHz peak at 10 mm
moved 62° off axis.

## Can a solid dielectric move resonance?

Yes. [Ohio State put a block inside a loop](https://etd.ohiolink.edu/acprod/odb_etd/ws/send_file/send?accession=osu1751460070493946&disposition=inline#page=25).
With relative permittivity 10, resonance fell **9.4%**. NEC-2 and OpenNEC
omit the block, giving zero change. Modern included the solid and gave a
**9.5%** drop. The published calculation gave about 10.9%.

There is an important approximation here. Modern needs a **flat strip**
in place of the closed round wire in this experiment. Near resonance
the measured conductance was 23.5 mS and the strip model gave 28.9 mS.
The shift is better evidence than the match.

[Eyraud and colleagues](https://www.fresnel.fr/perso/chaumet/articlepdf/Eyraud_RS_08.pdf#page=6)
isolated the material by illuminating a 79.9 mm polyethylene cube. We
tested Modern's dielectric solver directly, with the measured permittivity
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
   on the box found up to 4.7% excess radiation with Modern.
2. **Deep nulls and rear lobes.** Going from three to five elements improved the
   [measured front-to-back ratio](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote688.pdf#page=26)
   from 8 to 15 dB. All three reconstructions predicted a decrease.
3. **Surroundings.** A real screen has edges. A liquid tank has a wall.
   The half-space calculation misses both. We can [model an insulated
   feeder beside a wall over soil](insulated-doublet.md). The complete
   installation still lacks a measurement.

[Measurements, controls and reproduction steps](validation.md#how-close-is-the-prediction-to-a-real-antenna)
· [How the solvers work](how-it-works.md)
· [Run in NEC-2 compatibility mode](solver-interface.md#change-one-choice)
