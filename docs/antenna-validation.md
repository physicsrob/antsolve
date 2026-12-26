# Antenna validation against published measurements

[Antsolve](../README.md) · [Documentation](README.md) · [Print edition (PDF, 27 pages)](Antsolve-antenna-accuracy.pdf)

This December 2026 report compares Fortran NEC-2, OpenNEC 2.5.1 and Antsolve against published measurements from 19 experiments. Choose an experiment to see the setup, how each program modeled it, the measured and predicted values, and the original sources.

For a shorter account, see [where the models agree with measurements and where they fall short](accuracy.md). The [numerical checks](validation.md) cover mesh sensitivity, power balance and agreement with other calculations.

## Overview

The overview gives the mean absolute error across the indicated readings. The two-wire feed uses root mean square error. **Bold** marks the smallest error among at least two comparable predictions. Ties at the displayed precision share bold.

A superscript ᶜ marks a control that omits a material, such as a bare wire in place of an insulated one. Controls and bounds are unranked. A dash means no result. [How the comparisons were scored](#measurement-and-scoring-methods)

| Experiment | Quantity | Readings | NEC-2 | OpenNEC | Antsolve |
|---|---|---:|---:|---:|---:|
| [Yagi arrays](#1-yagi-arrays-at-400-mhz) | Forward gain, dB | 6 | **0.27** | **0.27** | 0.29 |
| [Broadband dipole](#2-broadband-dipole-impedance-and-gain) | Impedance, Ω | 66 | 71.8 | 71.8 | **63.4** |
| [Insulated dipole](#3-fully-insulated-dipole) | G and B, mS | 40 | 3.24ᶜ | **0.58** | 0.73 |
| [Partial sleeve](#4-monopole-with-a-partial-dielectric-sleeve) | G and B, mS | 23 | 2.29ᶜ | 1.09 | **1.01** |
| [Insulated loop](#5-insulated-square-loop) | G and B, mS | 5 | 5.03ᶜ | 1.35 | **0.82** |
| [Cylinder diameter](#6-cylinder-diameter-and-resonant-height) | Height, cm | 8 | **4.9** | **4.9** | 7.1 |
| [286 mm cylinder and feed pin](#7-feed-impedance-of-a-286-mm-cylinder) | Impedance, Ω | 12 | 371.1 | 371.1 | **7.1** |
| [Monopole on a box](#8-monopole-on-a-conducting-box) | Admittance, mS | 16 | 14.13 | 14.14 | **4.84** |
| [Two-wire feed](#9-dipole-fed-by-a-two-wire-line) | Reflection, RMS | 5 | 0.147 | 0.147 | **0.089** |
| [Range height scans](#10-minimum-path-loss-in-a-receiver-height-scan) | Minimum loss, dB | 36 | 0.56 | 0.56 | **0.50** |
| [Elevated radials](#11-vertical-antenna-with-four-elevated-radials) | Impedance, Ω | 3 | 3.68ᶜ | 3.68ᶜ | 2.23ᶜ |
| [Rods, infinite plane](#12-rod-resistance-above-a-finite-metal-screen) | R at measured f, Ω | 12 | 13.94 | 13.94 | **13.46** |
| [Rods, finite square](#12-rod-resistance-above-a-finite-metal-screen) | R at measured f, Ω | 12 | 5.55 | 5.56 | **2.10** |
| [Dipoles over liquid](#13-dipoles-above-two-calibration-liquids) | Impedance, Ω | 6 | 12.01 | 12.01 | **8.20** |
| [Liquid substitution](#13-dipoles-above-two-calibration-liquids) | Change in Z, Ω | 3 | 1.14 | 1.14 | **1.11** |
| [Dipole and sphere](#14-dipole-beside-a-dielectric-sphere) | Pattern, dB | 114 | 4.30ᶜ | 4.30ᶜ | 2.32 |
| [Loop with a dielectric block](#15-wire-loop-with-a-dielectric-block) | Resonance shift, percentage points | 2 | 5.45ᶜ | 5.45ᶜ | 0.60 |
| [Cube scattering](#16-scattering-from-a-polyethylene-cube) | Co-polar, 90°, dB | 27 | — | — | 0.65 |
| [Cube scattering](#16-scattering-from-a-polyethylene-cube) | Co-polar, 30°, dB | 27 | — | — | 0.92 |
| [125 mm monopole](#17-125-mm-monopole-on-four-copper-disks) | Impedance, Ω | 4 | 7.81 | 7.82 | **1.59** |
| [Rod and disk sizes](#18-monopoles-of-varying-length-and-radius) | Reflection magnitude | 14 | 0.0334 | 0.0334 | **0.0114** |
| [Coupled rods](#19-currents-on-two-parallel-rods) | Common, mA/V | 15 | 0.89 | 0.89 | **0.87** |
| [Coupled rods](#differential-current-and-probe-response) | Differential, mA/V | 15 | **2.03** | **2.03** | 3.70 |
| [Rods, resonance](#resonance-of-a-rod-on-a-square-screen) | Frequency, % | 12 | **0.73** | **0.73** | 0.83 |
| [Rods, resonance](#resonance-of-a-rod-on-a-square-screen) | R at predicted f, Ω | 12 | 6.96 | 6.96 | **2.85** |
| [Rods, target frequency](#rod-cuts-for-a-target-resonance) | Cut length, mm | 12 | **2.11** | **2.11** | 2.32 |

*Z* is impedance, *R* resistance, *f* frequency, *G* conductance and *B* susceptance. The rod study reports **twice the monopole resistance** for both measured and predicted resonances.

Both cylinder comparisons use the Antsolve gap drive. The box uses a 7.5 mm drive band. The sphere errors cover the visible 15 dB of six patterns.

Some square wire grids and all circular wire grids in NEC-2 and OpenNEC failed the power balance check. The errors above include these cases. Small differences between solvers can fall within measurement uncertainty.

## 1. Yagi arrays at 400 MHz

### Experimental setup

The National Bureau of Standards (NBS) measured six matched Yagis against a matched folded dipole at the same height, three wavelengths above ground. The boom lengths ranged from 0.4 to 4.2 wavelengths. NBS also reported radiation patterns for the shorter arrays.

| Solver | Model |
|---|---|
| NEC-2 and OpenNEC | Free-space, lossless wires with the published element spacings and lengths. The folded driver and reference each use two half-wave arms spaced 0.025 wavelengths apart. Each long wire has 21 segments. |
| Antsolve | The same geometry and center drive, with Galerkin testing along the wires. Each solver calculates its own folded-dipole reference. All three omit the boom, matching hardware and range environment. |

### Measurements and predictions

#### Forward gain relative to the folded dipole, dB

| Elements | Boom, λ | Measured | NEC-2 | OpenNEC | Antsolve |
|---|---:|---:|---:|---:|---:|
| 3 | 0.4 | 7.10 | **6.77** | **6.77** | 6.70 |
| 5 | 0.8 | 9.20 | **8.97** | **8.97** | 8.93 |
| 6 | 1.2 | 10.20 | **10.17** | **10.17** | 10.12 |
| 12 | 2.2 | 12.25 | **11.96** | **11.96** | 11.95 |
| 17 | 3.2 | 13.40 | 13.07 | 13.07 | **13.09** |
| 15 | 4.2 | 14.20 | **13.82** | **13.82** | 13.81 |

#### Front-to-back ratio and half-power beamwidth

| Elements | Quantity | Measured | NEC-2 | OpenNEC | Antsolve |
|---|---|---:|---:|---:|---:|
| 3 | Front-to-back, dB | 8.00 | **14.47** | **14.47** | 14.94 |
| 3 | E-plane width, ° | 57.0 | **58.6** | **58.6** | 58.9 |
| 3 | H-plane width, ° | 72.0 | 88.1 | **88.0** | 89.1 |
| 5 | Front-to-back, dB | 15.00 | 12.84 | 12.84 | **14.17** |
| 5 | E-plane width, ° | 48.0 | 46.9 | 46.9 | **47.5** |
| 5 | H-plane width, ° | 56.0 | **57.2** | **57.2** | 58.2 |

NBS estimated gain accuracy at 0.5 dB. The three-element director is 0.424λ in Table 1. Using 0.442λ from [Fig. 9](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote688.pdf#page=19) gives front-to-back ratios of 8.54, 8.54 and 9.07 dB, respectively. The as-built length is uncertain.

These measurements cover the six NBS antennas. The [14-element Yagi with an offset mast](yagi.md#rear-rejection-with-an-offset-mast) is a separate simulation. This study gives no measured value for the effect of moving that mast.

### Sources

[P. P. Viezbicke, NBS TN 688, table 1](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote688.pdf#page=17) · [Pattern measurements, §3.6](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote688.pdf#page=26) · [Gain accuracy](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote688.pdf#page=11)

[Back to overview](#overview) · [Yagi patterns on the test range](yagi.md#rear-lobes-on-the-range)

## 2. Broadband dipole impedance and gain

### Experimental setup

Hertel measured one dipole’s feed impedance and used two parallel dipoles 1.19 m apart to infer broadside gain. Each arm was 71.4 mm long with a radius of 0.5 mm. Two 3.2 mm feed pins were 8 mm apart. We sampled the published traces from 500 to 3750 MHz in 50 MHz steps.

| Solver | Model |
|---|---|
| NEC-2 and OpenNEC | An isolated lossless dipole in free space. Each arm has 18 segments and each pin has one. The voltage spans two equal segments between the pin bases. |
| Antsolve | The same wire and feed geometry. All three use gain relative to accepted power and omit connectors, balun, cables and room reflections. Each resonance is a rising zero of reactance. |

### Measurements and predictions

![Measured and predicted linear broadside gain from 0.5 to 3.75 GHz and reactance near the first resonance.](figures/validation-broadband-dipole.svg)

Dots sample the measured traces. NEC-2 and OpenNEC overlap at this scale. We interpolated zero crossings on the same frequency grid for measurements and predictions.

| Quantity | Measured | NEC-2 | OpenNEC | Antsolve |
|---|---:|---:|---:|---:|
| First resonance, MHz | 948 | 929 | 929 | **930** |
| Second resonance, MHz | 2949 | **2869** | **2869** | **2869** |
| Z at 950 MHz, Ω | 76.3 + j1.9 | 77.5 + j18.4 | 77.5 + j18.4 | **75.2 + j17.8** |

#### Mean absolute errors over 66 frequencies

| Quantity | NEC-2 | OpenNEC | Antsolve |
|---|---:|---:|---:|
| Complex impedance, Ω | 71.8 | 71.8 | **63.4** |
| Broadside gain, linear | 0.085 | 0.085 | **0.057** |

### Sources

[T. W. Hertel, Georgia Tech dissertation (2001), §7.2.6](https://www.hertel.us/publications/thesis.pdf#page=188) · [Measured traces](https://www.hertel.us/publications/thesis.pdf#page=191)

[Back to overview](#overview) · [Impedance, gain and power](normalized-reports.md)

## 3. Fully insulated dipole

### Experimental setup

Peters and Richmond measured a 203.2 mm dipole with a 0.3175 mm wire radius and a 1.8542 mm jacket radius. Relative permittivity was 2.3. G and B were sampled at different frequencies.

| Solver | Model |
|---|---|
| NEC-2 | Bare metal control. Each arm has 50 segments. The center drive spans 2 mm. |
| OpenNEC | The same wire with [LD 7 insulation input](https://github.com/maurymarkowitz/OpenNEC/blob/8ae388e305db7d1b1e2d0f4075e449e022793405/tests/ld7_insulated_test.deck) for the measured jacket. |
| Antsolve | An axisymmetric field solution for the round conductor and its lossless jacket, with the same drive width. All three calculations use perfect metal. |

### Measurements and predictions

<picture>
  <source media="(max-width: 720px)" srcset="figures/jacket-comparison-narrow.svg">
  <img src="figures/jacket-comparison.svg" alt="Conductance and susceptance against frequency for the measured and modeled coated dipole.">
</picture>

The plot shows the resonance region. The errors use all 40 markers, including those outside this frequency window.

| Quantity | Measured | NEC-2 | OpenNEC | Antsolve |
|---|---:|---:|---:|---:|
| Resonance, MHz | ≈633 | 702ᶜ | **630** | 624 |

| Mean absolute error, mS | NEC-2 | OpenNEC | Antsolve |
|---|---:|---:|---:|
| Conductance G, 16 points | 4.08ᶜ | **0.58** | 0.64 |
| Susceptance B, 24 points | 2.69ᶜ | **0.58** | 0.78 |
| All 40 points | 3.24ᶜ | **0.58** | 0.73 |

The falling zero of B is readable to about 9 MHz. The published NEC-4.2 result is near 620 MHz. The superscript ᶜ identifies the bare-wire control.

### Sources

[Peters and Richmond, figures 8–9](https://archive.org/download/DTIC_ADA124364/DTIC_ADA124364.pdf#page=43) · [Stearns, published NEC-4.2 curve](https://www.fars.k6ya.org/docs/Stearns_K6OIK-Insulated_Wire_Models_Part_1_Lossless_Insulations-QEX-Nov_Dec_2024.pdf#page=9)

[Back to overview](#overview) · [How the insulation changes resonance](coated-dipole.md#what-did-the-experiment-measure)

## 4. Monopole with a partial dielectric sleeve

### Experimental setup

Popović, Djordjević and Kirćanski measured a 126.2 mm monopole of radius 3 mm, first bare and then with a sleeve over the top 100.1 mm. The sleeve had an outer radius of 5 mm and relative permittivity 2.1.

![A sleeve covers the top 100.1 mm of the rod. The lower 26.1 mm remains exposed.](figures/validation-partial-sleeve.svg)

| Solver | Model |
|---|---|
| NEC-2 | Bare metal in both runs. The rod and its mirror form a 252.4 mm dipole. All models double the dipole admittance to get the monopole result. |
| OpenNEC | The same 10.44 mm drive on the full dipole, with LD 7 on the covered sections only. The exposed center has five segments. Each outer section has 15. |
| Antsolve | An axisymmetric tube with the sleeve ending 26.1 mm above the plane. The conductor, image convention and voltage span match the wire calculations. |

### Measurements and predictions

#### Resonance from the measured frequency grid, MHz

| State | Measured | NEC-2 | OpenNEC | Antsolve |
|---|---:|---:|---:|---:|
| Bare | 546.80 | 544.01 | 544.01 | **546.93** |
| Sleeved | 528.35 | 543.92ᶜ | 532.56 | **527.05** |
| Frequency drop | 18.45 | 0.09ᶜ | 11.46 | **19.88** |

#### Mean absolute errors in admittance components, mS

| Readings | NEC-2 | OpenNEC | Antsolve |
|---|---:|---:|---:|
| Bare, 22 readings | 0.87 | 0.87 | **0.69** |
| Sleeved, 23 readings | 2.29ᶜ | 1.09 | **1.01** |

The markers bracketing each zero are about 50 MHz apart. The two grids give the bare curve an apparent 0.09 MHz shift. A separate Antsolve model with a coaxial opening gave 19.30 MHz. Dense sweeps gave 16.48 MHz with LD 7 and 27.62 MHz with the voltage band.

### Sources

[Popović et al., figures 4a and 5](https://archive.org/download/radioelectronice00unse_6/radioelectronice00unse_6.pdf#page=46) · 45 readable markers

[Back to overview](#overview) · [Specify a jacket and feed gap](insulation.md#specify-the-metal-feed-and-insulation)

## 5. Insulated square loop

### Experimental setup

Ohio State measured a square loop with a perimeter of 203.2 mm. The round wire had a radius of 0.3175 mm and a jacket of outer radius 1.8542 mm and relative permittivity 2.3.

![The square loop has its source centered on the right side. A concentric jacket surrounds the wire.](figures/validation-insulated-square-loop.svg)

The feed is assumed to be at mid-side. The wire is enlarged at left. The cross section at right is to scale.

| Solver | Model |
|---|---|
| NEC-2 | Bare wire, a 2 mm drive centered on one side and 24 segments per undriven side. |
| OpenNEC | Same loop and drive with LD 7 for the specified jacket radius and permittivity. |
| Antsolve | The jacket follows the round wire around all four bends. Each bend radius is twice the jacket radius. The perimeter and 2 mm drive stay fixed. A thin-layer model accounts for polarization in the jacket. |

### Measurements and predictions

#### Admittance markers by perimeter in wavelengths, mS

| Component | Perimeter / λ | Measured | NEC-2 | OpenNEC | Antsolve |
|---|---:|---:|---:|---:|---:|
| G | 0.9306 | 7.87 | 1.39ᶜ | **8.16** | 8.48 |
| B | 0.94951 | 1.12 | 4.03ᶜ | **1.21** | 1.32 |
| B | 0.97117 | 0.02 | 4.38ᶜ | −1.82 | **−0.82** |
| B | 0.98771 | −0.73 | 4.60ᶜ | −3.05 | **−1.87** |
| B | 1.01678 | −1.27 | 4.78ᶜ | −3.47 | **−2.60** |

#### Resonant perimeter in wavelengths

| Quantity | Measured | NEC-2 | OpenNEC | Antsolve |
|---|---:|---:|---:|---:|
| Falling zero of B | ≈0.971 | 1.111ᶜ | 0.957 | **0.962** |

Mean errors were 5.03 mS bare, 1.35 mS with OpenNEC and 0.82 mS with Antsolve. The graph allows about ±0.010 in perimeter / λ. Varying the bend radius or drive width moved the Antsolve zero from 0.958 to 0.965.

### Sources

[Ohio State measurements via S. Stearns, QEX (2024), figures 6–7](https://www.fars.k6ya.org/docs/Stearns_K6OIK-Insulated_Wire_Models_Part_1_Lossless_Insulations-QEX-Nov_Dec_2024.pdf#page=9)

[Back to overview](#overview) · [Model a loop with rounded corners](assemblies.md#close-a-loop-of-round-wire)

## 6. Cylinder diameter and resonant height

### Experimental setup

At 60 MHz Brown and Woodward measured the height above a 12 ft screen where each cylinder’s reactance fell through zero near maximum resistance. The base clearance was 13.9 mm.

| Solver | Model |
|---|---|
| NEC-2 and OpenNEC | A 6.35 mm pin feeds a wire of the cylinder’s radius above an infinite plane. The body has 12 segments and no explicit end plate. |
| Antsolve | Flat ends, with a gap drive over an infinite plane or a coaxial pin through a 12 ft disk in air. [See the feed diagram](#7-feed-impedance-of-a-286-mm-cylinder). |

### Measurements and predictions

![The measured height decreases as diameter increases. Neither wire scan bracketed the last crossing.](figures/validation-cylinder-height.svg)

For the 6.9 mm cylinder, [shifting the reference plane along the coax](https://github.com/physicsrob/antsolve/blob/3ff7284719daa5f3be391dd0d52d8e257b1361d7/research/validation/coaxial/peak.md#results) until the disk model gives zero reactance at the measured height would also give a resistance of 1,377 Ω. The measured curve in figure 2 peaks near 980 Ω, so a shift in the reference plane alone cannot explain the difference.

#### Height at the upper zero of reactance, cm

| Diameter, mm | Measured | NEC-2 | OpenNEC | Antsolve gap | Coax + disk |
|---|---:|---:|---:|---:|---:|
| 6.9 | 227.5 | **224.2** | **224.2** | 223.5 | 217.8 |
| 13.9 | 221.4 | **217.8** | **217.8** | 216.3 | 211.8 |
| 27.8 | 211.0 | **207.8** | **207.8** | 204.8 | 201.8 |
| 41.6 | 201.5 | **198.7** | **198.7** | 194.8 | 192.7 |
| 55.5 | 193.1 | **189.7** | **189.7** | 185.5 | 184.4 |
| 69.4 | 185.0 | **180.4** | **180.4** | 176.7 | 176.7 |
| 83.3 | 177.8 | **170.5** | **170.5** | 168.5 | 169.6 |
| 97.2 | 170.4 | 159.6 | 159.6 | 160.7 | **162.9** |
| 111.0 | 163.1 | 146.9 | 146.9 | 153.2 | **156.8** |
| 124.9 | 155.0 | — | — | 145.9 | **151.1** |

Mean error on the first eight rods was 4.9 cm for both wire programs, 7.1 cm for the gap and 8.7 cm for coax + disk. At 16 segments both wire errors rose to 7.8 cm. A dash indicates no crossing in the scan.

### Sources

[Brown and Woodward, Proceedings of the IRE (1945), figure 1](https://www.worldradiohistory.com/Archive-IRE/40s/IRE-1945-04.pdf#page=83) · [Figure 2](https://www.worldradiohistory.com/Archive-IRE/40s/IRE-1945-04.pdf#page=84) · [Figure 5, solid curve](https://www.worldradiohistory.com/Archive-IRE/40s/IRE-1945-04.pdf#page=85)

[Back to overview](#overview) · [When does a pipe stop behaving like a wire?](accuracy.md#when-does-a-pipe-stop-behaving-like-a-wire)

## 7. Feed impedance of a 286 mm cylinder

### Experimental setup

Brown and Woodward measured the complex feed impedance at 12 heights from 0.28 to 3.33 m. The cylinder diameter stayed at 286 mm and frequency at 60 MHz. A coaxial line below the 12 ft screen drove the center of the bottom plate.

![The coax shield meets the metal screen. The center pin passes through the screen opening and touches the underside of the cylinder. The rest of the bottom plate sits 13.9 mm above the screen.](figures/validation-cylinder-gap.svg)

The pin connects the coax center conductor to the bottom plate. The coax shield connects to the screen. The plate and screen are separated by air. Gap and connector enlarged for clarity.

| Solver | Model |
|---|---|
| NEC-2 and OpenNEC | A wire pin feeds a wire 45 times larger in radius over an infinite plane. The body goes from four to eight segments at 1.39 m. EK uses the extended NEC-2 kernel. |
| Antsolve | Both models have flat ends. The gap model drives a 6.35 mm circle over an infinite plane. Coax + disk includes the pin, an air-filled line and a 12 ft disk in free space. The lab screen rested on soil. |

### Measurements and predictions

#### Feed impedance at 1.39 m, Ω

| Mesh | Measured | NEC-2 | OpenNEC | NEC-2 EK | Antsolve gap | Coax + disk |
|---|---:|---:|---:|---:|---:|---:|
| First mesh | 42.0 − j39.5 | 391.0 − j397.2 | 391.1 − j397.2 | 344.4 − j384.6 | 27.8 − j35.4 | **32.7 − j44.5** |
| Finer mesh | 42.0 − j39.5 | 295.8 − j1200.7 | 295.8 − j1200.7 | 146.5 − j814.4 | 27.8 − j35.4 | **32.7 − j44.5** |

#### Mean absolute impedance error over 12 heights, Ω

| Mesh | NEC-2 | OpenNEC | NEC-2 EK | Antsolve gap | Coax + disk |
|---|---:|---:|---:|---:|---:|
| First mesh | 371.08 | 371.09 | 345.88 | 7.11 | **6.74** |
| Finer mesh | 1049.24 | 1049.27 | 694.65 | **7.11** | — |

The overview uses the gap model. The disk was refined only at 1.39 m. The two wire programs gave negative resistance on a separate surface mesh. [See all 12 heights](#feed-impedance-at-all-12-heights).

### Feed impedance at all 12 heights

Heights start at the screen. Impedances in Ω use the first wire mesh, finer Antsolve gap mesh and first Antsolve coax mesh. The shortest rod’s resistance was unresolved. [Setup and feed diagram](#7-feed-impedance-of-a-286-mm-cylinder).

| Height, m | Measured | NEC-2 | OpenNEC | Antsolve gap | Coax + disk |
|---|---:|---:|---:|---:|---:|
| 0.278 | 0.0 − j40.0 | 7.2 − j518.7 | 7.2 − j518.7 | 0.3 − j31.1 | **0.2 − j31.3** |
| 0.555 | 1.0 − j29.0 | 30.6 − j417.2 | 30.6 − j417.2 | **1.7 − j23.9** | 1.2 − j23.8 |
| 0.833 | 5.0 − j16.0 | 73.0 − j133.7 | 73.0 − j133.7 | **7.3 − j15.8** | 6.1 − j13.8 |
| 1.110 | 20.0 − j10.0 | 270.7 − j122.4 | 270.7 − j122.4 | **24.8 − j15.0** | 31.7 − j7.7 |
| 1.388 | 42.0 − j39.5 | 391.0 − j397.2 | 391.1 − j397.2 | 27.8 − j35.4 | **32.7 − j44.5** |
| 1.666 | 21.0 − j51.0 | 244.1 − j523.9 | 244.1 − j523.9 | 16.5 − j40.2 | **14.7 − j44.7** |
| 1.943 | 11.0 − j47.0 | 152.4 − j517.7 | 152.4 − j517.7 | 10.5 − j38.1 | **8.8 − j39.9** |
| 2.221 | 8.0 − j44.0 | 107.1 − j489.4 | 107.1 − j489.4 | 7.5 − j35.2 | **6.4 − j36.0** |
| 2.498 | 6.0 − j39.0 | 80.1 − j381.3 | 80.1 − j381.3 | 5.9 − j32.2 | **5.4 − j32.5** |
| 2.776 | 5.0 − j34.0 | 70.2 − j346.9 | 70.2 − j346.9 | 5.3 − j28.7 | **5.2 − j28.9** |
| 3.054 | 7.0 − j28.0 | 82.3 − j296.1 | 82.3 − j296.1 | 6.3 − j24.2 | **6.3 − j24.6** |
| 3.331 | 12.0 − j21.0 | 152.9 − j234.1 | 152.9 − j234.1 | **11.6 − j19.1** | 10.7 − j19.1 |

### Sources

[Brown and Woodward (1945), figures 13–14, curve A](https://www.worldradiohistory.com/Archive-IRE/40s/IRE-1945-04.pdf#page=87) · [NEC-2 wire limits](https://www.nec2.org/part_3/secii.html) · [Brown and Woodward, figs. 13–14](https://www.worldradiohistory.com/Archive-IRE/40s/IRE-1945-04.pdf#page=87)

[Back to overview](#overview) · [Model a coaxial feed](coaxial-feed.md)

## 8. Monopole on a conducting box

### Experimental setup

Bhattacharya, Long and Wilton mounted a 60 mm monopole of radius 0.8 mm on a 100 mm metal cube. One feed was centered and one was 51.5 mm toward a corner along the diagonal. Measurements at eight frequencies per position were read from Burke’s replot.

| Solver | Model |
|---|---|
| NEC-2 and OpenNEC | Eight wire segments meet a box with an 11 × 11 grid per face. A 7.5 mm drive feeds the wire. An infinite plane replaces the 780 mm square ground sheet. |
| Antsolve | A hollow rod shares its lower rim with the roof mesh. The box walls join the 780 mm square sheet. A 7.5 mm voltage band drives the base. The published NEC-5 models use different meshes and feeds. |

### Measurements and predictions

![Centered rod. Dots are measured conductance and susceptance. Curves join the predicted values at the same eight frequencies.](figures/validation-box-admittance.svg)

Center position. OpenNEC overlaps NEC-2 at this scale. [Compare both positions](#admittance-at-both-feed-positions).

| Location at 1140 MHz, mS | Measured | NEC-2 | OpenNEC | Antsolve |
|---|---:|---:|---:|---:|
| Center | 44.50 + j0.00 | 20.55 + j23.14 | 20.53 + j23.14 | **40.28 + j13.28** |
| Offset | 20.10 + j6.20 | 14.03 + j11.36 | 14.03 + j11.36 | **18.93 + j7.42** |

#### Mean absolute admittance error, mS

| Location | NEC-2 | OpenNEC | Antsolve | NEC-5 (1) | NEC-5 (2) |
|---|---:|---:|---:|---:|---:|
| Center, 8 samples | 22.07 | 22.08 | **8.16** | 12.38 | 9.85 |
| Offset, 8 samples | 6.19 | 6.19 | **1.53** | 3.21 | 2.67 |
| Both, 16 samples | 14.13 | 14.14 | **4.84** | 7.80 | 6.26 |

The earlier Antsolve wire and patch model averaged 6.73 mS at the center and 2.01 mS off center. The bonded tube improves seven of eight offset predictions and two at the center. The overall mean rises from 4.37 to 4.84 mS. A separate [coaxial model](#monopole-on-a-box-with-a-coaxial-feed) averages 4.41 mS.

### Monopole on a box with a coaxial feed

Use the same sixteen admittances as the [rod on the 100 mm cube](#8-monopole-on-a-conducting-box). The 60 mm rod stands at the center of the roof or 51.5 mm toward a corner. Neither the connector dimensions nor the instrument reference plane are known.

| Solver | Model |
|---|---|
| NEC-2 and OpenNEC | The same segmented rod and patched box as in the [original comparison](#8-monopole-on-a-conducting-box). One segment spanning 7.5 mm carries the source. The ground plane is infinite. |
| Antsolve | The overview uses the 7.5 mm band on an open tube. A research model continues the pin through the roof into a 16 mm air line of about 50 Ω. It models both conductors, refines the tube and caps the tip. Voltage and current are read at the roof. Both models use Burke’s 780 mm square sheet. |

| At 1140 MHz, mS | Measured | NEC-2 | OpenNEC | Antsolve band | Antsolve coax |
|---|---:|---:|---:|---:|---:|
| Center | 44.50 + j0.00 | 20.55 + j23.14 | 20.53 + j23.14 | 40.28 + j13.28 | **41.61 + j12.18** |
| Offset | 20.10 + j6.20 | 14.03 + j11.36 | 14.03 + j11.36 | **18.93 + j7.42** | 19.24 + j8.13 |

| Mean absolute error | NEC-2 | OpenNEC | Antsolve band | Antsolve coax |
|---|---:|---:|---:|---:|
| Center, mS | 22.07 | 22.08 | 8.16 | **7.10** |
| Offset, mS | 6.19 | 6.19 | **1.53** | 1.72 |
| Both, mS | 14.13 | 14.14 | 4.84 | **4.41** |
| Center, Ω | 23.25 | 23.27 | 7.57 | **6.02** |
| Offset, Ω | 18.28 | 18.30 | 5.27 | **5.04** |
| Both, Ω | 20.77 | 20.78 | 6.42 | **5.53** |

The two sets of errors use the same readings. At 1140 MHz the coax model misses by 12.51 and 2.12 mS, or 6.49 and 4.82 Ω. The smaller impedance at the center amplifies the error in admittance. [All sixteen complex admittances](#admittance-at-both-feed-positions).

#### Tip and feed changes at 1140 MHz on the same outer mesh

| Center or offset, mS | Measured | Band, open tip | Band, cap | Coax, cap |
|---|---:|---:|---:|---:|
| Center | 44.50 + j0.00 | 40.68 + j12.26 | 41.14 + j11.06 | 41.61 + j12.18 |
| Offset | 20.10 + j6.20 | 18.90 + j7.34 | 19.02 + j7.09 | 19.24 + j8.13 |

These unranked controls keep the refined mesh outside the opening. At the center, closing the tip lowers susceptance from 12.26 to 11.06 mS. Inserting the line raises it to 12.18 mS. The measured value is zero.

#### Apparatus and graph uncertainty

Murray reported a 1050 mm sheet. At 1100 MHz two readings of the same published center curve differ by 7 mS in susceptance. These discrepancies limit what the residual can tell us about the original connector.

### Admittance at both feed positions

Admittances in mS at the center and 51.5 mm away. The readings come from Burke’s replot. [Original settings and published NEC-5 errors](#8-monopole-on-a-conducting-box) · [Coaxial feed model](#monopole-on-a-box-with-a-coaxial-feed).

| Mount | MHz | Measured | NEC-2 | OpenNEC | Antsolve band | Antsolve coax |
|---|---:|---:|---:|---:|---:|---:|
| Center | 1060 | 18.00 + j29.00 | 4.69 + j17.62 | 4.69 + j17.61 | 10.53 + j24.31 | **11.54 + j26.14** |
| Center | 1120 | 45.00 + j16.00 | 14.38 + j23.13 | 14.36 + j23.13 | 33.34 + j22.74 | **35.60 + j22.66** |
| Center | 1140 | 44.50 + j0.00 | 20.55 + j23.14 | 20.53 + j23.14 | 40.28 + j13.28 | **41.61 + j12.18** |
| Center | 1160 | 38.50 − j9.50 | 27.55 + j20.10 | 27.53 + j20.11 | 41.08 + j1.46 | **41.08 + j0.38** |
| Center | 1180 | 31.00 − j15.00 | 32.95 + j13.34 | 32.94 + j13.36 | 36.35 − j7.86 | **35.63 − j8.18** |
| Center | 1200 | 25.00 − j15.50 | 34.29 + j4.77 | 34.28 + j4.80 | 29.65 − j12.83 | **28.86 − j12.44** |
| Center | 1280 | 12.00 − j12.20 | 19.79 − j10.17 | 19.80 − j10.16 | **13.29 − j12.58** | 13.12 − j11.45 |
| Center | 1340 | 9.40 − j8.00 | 12.98 − j9.75 | 12.99 − j9.75 | 9.26 − j10.13 | **9.24 − j8.94** |
| Offset | 1060 | 13.00 + j12.00 | 7.54 + j11.72 | 7.54 + j11.71 | **11.63 + j12.28** | 12.07 + j13.24 |
| Offset | 1120 | 19.20 + j8.10 | 12.11 + j11.97 | 12.11 + j11.97 | **17.39 + j9.45** | 17.78 + j10.21 |
| Offset | 1140 | 20.10 + j6.20 | 14.03 + j11.36 | 14.03 + j11.36 | **18.93 + j7.42** | 19.24 + j8.13 |
| Offset | 1160 | 20.70 + j4.00 | 15.97 + j10.19 | 15.96 + j10.19 | **19.93 + j4.96** | 20.14 + j5.66 |
| Offset | 1180 | 20.40 + j0.80 | 17.66 + j8.41 | 17.66 + j8.41 | **20.22 + j2.27** | 20.32 + j3.01 |
| Offset | 1200 | 20.00 − j1.10 | 18.84 + j6.11 | 18.83 + j6.11 | **19.73 − j0.32** | 19.76 + j0.49 |
| Offset | 1280 | 15.00 − j5.00 | 16.88 − j2.69 | 16.88 − j2.69 | 14.08 − j5.84 | **14.09 − j4.76** |
| Offset | 1340 | 11.20 − j4.30 | 12.89 − j5.06 | 12.89 − j5.06 | 10.60 − j6.35 | **10.65 − j5.18** |

### Sources

[Bhattacharya et al. (1987)](https://doi.org/10.1109/TAP.1987.1144172) · Burke, *NEC-5 Validation Manual*, LLNL-SM-791163 (2019), p. 33, figs. 3.1.3–4 · [Molina, table 1](https://upload.wikimedia.org/wikipedia/commons/0/04/Numerical_electromagnetic_models_of_cube-shaped_boxes_an_initial_investigation_for_near-field_prediction_of_HF_shipboard_environments_%28IA_numericalelectro00moli%29.pdf#page=31) · [Murray, section 5.4.3](https://livrepository.liverpool.ac.uk/3175112/1/DX180633.pdf#page=150)

[Back to overview](#overview) · [Model a rod bonded to a box](bond.md)

## 9. Dipole fed by a two-wire line

### Experimental setup

Iizuka and King varied the dipole half-length at 833.33 MHz. The brass tubes were 6.36 mm in diameter on 12.70 mm centers. They reported the terminal admittance Y at the arms. We converted it to a voltage reflection coefficient Γ = (Y<sub>c</sub> − Y) / (Y<sub>c</sub> + Y) with Y<sub>c</sub> = 6.33 mS.

| Solver | Model |
|---|---|
| NEC-2 and OpenNEC | Straight wires turn 90° at the arms. Each 450 mm feeder leg has 36 intervals. A 12.70 mm bridge at the bottom carries the source. A wave fit along the line gives reflection at the arms. |
| Antsolve | Round tubes with 4.77 mm bends and a 3.50 mm drive, through angular order three. All fits use currents 90–360 mm below the arms. |

### Measurements and predictions

#### Complex voltage reflection at the dipole terminals

| Half-length, mm | Measured | NEC-2 | OpenNEC | Antsolve tube |
|---|---:|---:|---:|---:|
| 57 | 0.473 − j0.844 | 0.256 − j0.855 | 0.256 − j0.855 | **0.356 − j0.820** |
| 86 | −0.264 − j0.219 | −0.359 − j0.196 | −0.359 − j0.196 | **−0.297 − j0.196** |
| 115 | 0.347 + j0.251 | 0.186 + j0.291 | 0.186 + j0.291 | **0.246 + j0.289** |
| 143 | 0.664 + j0.089 | 0.545 + j0.135 | 0.545 + j0.135 | **0.587 + j0.133** |
| 172 | 0.747 − j0.124 | 0.660 − j0.100 | 0.660 − j0.100 | **0.696 − j0.084** |

| Reflection error | NEC-2 | OpenNEC | Antsolve |
|---|---:|---:|---:|
| Root mean square | 0.147 | 0.147 | **0.089** |

<picture>
  <source media="(max-width: 720px)" srcset="figures/feeder-current-narrow.svg">
  <img src="figures/feeder-current.svg" alt="Calculated current density on the tube cross section and comparison of reflection errors for uniform and varying circumferential current.">
</picture>

Antsolve tube current and reflection errors for two angular resolutions.

RMS errors were 0.112 with Antsolve wires, 0.117 with uniform tube current and 0.089 with varying current. Four of five tube estimates missed the 0.05 target. This balanced fixture does not establish common-mode accuracy.

### Sources

[Iizuka and King, Journal of Research of the NBS 66D (1962), case II](https://nvlpubs.nist.gov/nistpubs/jres/66D/jresv66Dn6p775_A1b.pdf#page=3)

[Back to overview](#overview) · [How to read both feeder currents](feeder-site.md#read-the-currents-on-both-wires)

## 10. Minimum path loss in a receiver height scan

### Experimental setup

NBS fixed one dipole at 2 m and varied the receiver height. The lab recorded the lowest loss for each combination of six frequencies, three separations and two polarizations.

![The transmitter stays at two meters. The receiver scans vertically at each of three horizontal distances. The drawing shows horizontal polarization.](figures/validation-height-scan.svg)

Horizontal polarization shown. The receiver scanned 1–4 m at 3 m and 10 m separation, and 2–6 m at 30 m.

| Solver | Model |
|---|---|
| NEC-2 and OpenNEC | Two dipoles over a perfect plane, each with 17 segments graded from a 10 mm center. Received power comes from the load current. Source and load are 100 Ω. |
| Antsolve | Same antennas and plane. Antsolve converts two-port admittance to transmission at 100 Ω. Each solver scans in 1 cm steps and selects its own minimum. |

### Measurements and predictions

#### Minimum loss, vertical polarization at 30 m, dB

| Frequency, MHz | Measured | NEC-2 | OpenNEC | Antsolve |
|---|---:|---:|---:|---:|
| 97 | 31.60 | 32.59 | 32.59 | **32.30** |
| 143 | 36.70 | **36.14** | **36.14** | 35.94 |
| 210 | 38.50 | 40.40 | 40.40 | **40.24** |
| 311 | 46.10 | **44.42** | **44.42** | 44.30 |
| 459 | 46.30 | **46.06** | **46.06** | 46.00 |
| 1000 | 51.70 | **52.57** | **52.57** | 52.73 |

| Mean absolute error, dB | NEC-2 | OpenNEC | Antsolve |
|---|---:|---:|---:|
| Horizontal, 18 scans | 0.33 | 0.33 | **0.26** |
| Vertical, 18 scans | 0.79 | 0.79 | **0.75** |
| Both, 36 scans | 0.56 | 0.56 | **0.50** |

The error table includes all three separations. Each solver fell within the NBS measurement allowance of ±1.47 dB on 34 of 36 scans. [See all 36 minima](#minimum-path-loss-for-all-36-scans).

### Minimum path loss for all 36 scans

The two tables give the minimum measured and predicted path loss in dB for each frequency and antenna separation.

#### Horizontal polarization, dB

| Frequency, MHz | Separation, m | Measured | NEC-2 | OpenNEC | Antsolve |
|---|---:|---:|---:|---:|---:|
| 97 | 3 | 13.10 | 13.50 | 13.50 | **13.12** |
| 97 | 10 | 22.10 | 22.44 | 22.44 | **22.07** |
| 97 | 30 | 34.60 | **34.75** | **34.75** | 34.42 |
| 143 | 3 | 17.00 | 17.34 | 17.34 | **17.11** |
| 143 | 10 | 25.90 | 26.25 | 26.25 | **26.04** |
| 143 | 30 | 36.20 | 36.64 | 36.64 | **36.44** |
| 210 | 3 | 20.90 | **20.97** | **20.97** | 20.80 |
| 210 | 10 | 29.30 | 29.48 | 29.49 | **29.32** |
| 210 | 30 | 39.00 | **39.03** | **39.03** | 38.88 |
| 311 | 3 | 23.90 | **23.89** | **23.89** | 23.76 |
| 311 | 10 | 32.70 | **32.36** | **32.36** | 32.22 |
| 311 | 30 | 42.30 | **41.91** | **41.91** | 41.78 |
| 459 | 3 | 27.70 | **27.42** | **27.42** | 27.36 |
| 459 | 10 | 36.40 | **36.37** | **36.37** | 36.30 |
| 459 | 30 | 45.50 | **45.40** | **45.40** | 45.34 |
| 1000 | 3 | 35.00 | 33.99 | 33.99 | **34.16** |
| 1000 | 10 | 43.50 | 43.06 | 43.06 | **43.22** |
| 1000 | 30 | 53.40 | 52.40 | 52.40 | **52.57** |

#### Vertical polarization, dB

| Frequency, MHz | Separation, m | Measured | NEC-2 | OpenNEC | Antsolve |
|---|---:|---:|---:|---:|---:|
| 97 | 3 | 19.10 | 19.67 | 19.67 | **19.37** |
| 97 | 10 | 23.10 | 24.43 | 24.43 | **24.14** |
| 97 | 30 | 31.60 | 32.59 | 32.59 | **32.30** |
| 143 | 3 | 20.90 | **20.35** | **20.35** | 20.14 |
| 143 | 10 | 29.00 | **27.92** | **27.92** | 27.70 |
| 143 | 30 | 36.70 | **36.14** | **36.14** | 35.94 |
| 210 | 3 | 22.80 | 23.42 | 23.42 | **23.24** |
| 210 | 10 | 30.70 | 31.54 | 31.54 | **31.36** |
| 210 | 30 | 38.50 | 40.40 | 40.40 | **40.24** |
| 311 | 3 | 26.40 | 26.79 | 26.79 | **26.67** |
| 311 | 10 | 34.90 | **33.97** | **33.97** | 33.85 |
| 311 | 30 | 46.10 | **44.42** | **44.42** | 44.30 |
| 459 | 3 | 30.20 | 30.24 | 30.24 | **30.18** |
| 459 | 10 | 37.50 | **37.00** | **37.00** | 36.94 |
| 459 | 30 | 46.30 | **46.06** | **46.06** | 46.00 |
| 1000 | 3 | 37.70 | 37.01 | 37.01 | **37.17** |
| 1000 | 10 | 44.20 | 43.80 | 43.80 | **43.96** |
| 1000 | 30 | 51.70 | **52.57** | **52.57** | 52.73 |

#### Mean absolute error over six frequencies, dB

| Polarization | Separation | NEC-2 | OpenNEC | Antsolve |
|---|---|---:|---:|---:|
| Horizontal | 3 m | 0.35 | 0.35 | **0.26** |
| Horizontal | 10 m | 0.28 | 0.28 | **0.17** |
| Horizontal | 30 m | 0.35 | 0.35 | **0.34** |
| Vertical | 3 m | 0.48 | 0.48 | **0.38** |
| Vertical | 10 m | 0.85 | 0.85 | **0.81** |
| Vertical | 30 m | **1.04** | **1.04** | 1.06 |

Bold values are selected separately for each polarization. Each calculated minimum uses the solver’s own receiver height. The experiment reports the minimum loss without the height at which it occurred.

### Sources

[R. G. FitzGerrell, NBS TN 1089 (1985), table 1](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote1089.pdf#page=14) · [Measurement allowance](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote1089.pdf#page=12)

[Back to overview](#overview) · [Ground calculations](design.md#which-ground-calculation)

## 11. Vertical antenna with four elevated radials

### Experimental setup

At 7.2 MHz, Rudy Severns raised the feed and all four radials of a 33.5 ft aluminum vertical. The radials were 33 ft lengths of insulated 18 AWG wire. The three readings below are feed impedances for the above-ground positions.

![The hub and all four orthogonal radial wires are raised together. A 33.5 foot vertical extends above the feed.](figures/validation-elevated-radials.svg)

The height h refers to the hub and all four radials. The length of the vertical stayed fixed.

| Solver | Model |
|---|---|
| NEC-2 and OpenNEC | Sommerfeld ground. The vertical uses a 1 inch diameter and 17 segments. Each radial has 16 segments and a 0.512 mm core radius. |
| Antsolve | Same 100 mm drive and graded wires. All use soil with εᵣ = 30 and σ = 0.015 S/m and omit the base, feed line, choke and unspecified coating. |

### Measurements and predictions

#### Feed impedance and change from the lowest to highest position, Ω

| Hub height | Measured | NEC-2 | OpenNEC | Antsolve |
|---|---:|---:|---:|---:|
| 6 in | 43.00 + j6.40 | 38.10 + j6.71ᶜ | 38.10 + j6.71ᶜ | 40.45 + j9.02ᶜ |
| 12 in | 40.60 + j0.08 | 36.85 + j0.39ᶜ | 36.85 + j0.39ᶜ | 39.21 + j1.40ᶜ |
| 48 in | 34.80 − j9.70 | 32.50 − j10.29ᶜ | 32.50 − j10.29ᶜ | 34.71 − j10.81ᶜ |
| 48 in minus 6 in | −8.20 − j16.10 | −5.60 − j17.00ᶜ | −5.60 − j17.00ᶜ | −5.74 − j19.83ᶜ |

#### Mean absolute impedance error for the three heights, Ω

| Wire segments | NEC-2 | OpenNEC | Antsolve |
|---|---:|---:|---:|
| Graded, 100 mm drive | 3.68ᶜ | 3.68ᶜ | 2.23ᶜ |
| Uniform arm cuts, 100 mm drive | 10.18ᶜ | — | 2.23ᶜ |
| Equal cuts, wider drive | 1.82ᶜ | — | 2.32ᶜ |

The overview uses graded segments. All three omit the insulation (ᶜ). With the radials on the soil, Severns measured 137 + j14.9 Ω. A separate research model gave 79.21 + j5.62 Ω assuming a 0.5 mm jacket with εᵣ = 2.3 touching flat soil. The jacket and contact profile are unknown.

### Sources

[R. Severns, QEX (2009), part 3, tables 1–2](https://www.antennasbyn6lf.com/ARRL_articles/QEX%20Mar-Apr%202009%20Ground%20systems%20part-3.pdf#page=2) · [Soil estimates, part 2](https://antennasbyn6lf.com/ARRL_articles/QEX%20Jan-Feb%202009%20Ground%20systems%20part-2.pdf)

[Back to overview](#overview) · [Wire models over soil](ground.md)

## 12. Rod resistance above a finite metal screen

### Experimental setup

Mann mounted twelve rods of diameter 6.35 mm on a 1.22 m square screen. We used each measured resonance frequency as input and compared twice the feed resistance, as in the experiment.

| Solver | Model |
|---|---|
| NEC-2 and OpenNEC | A wire rod meets a square wire grid, refined near the feed. Both programs also ran an image dipole for the infinite plane. |
| Antsolve | An open tube joins the square metal sheet. A voltage band matches the driven wire interval. The infinite plane uses a round image dipole. |

### Measurements and predictions

#### Finite square only · equivalent dipole resistance at measured resonance, Ω

| Height, mm | MHz | Measured | NEC-2 grid | OpenNEC grid | Antsolve sheet |
|---|---:|---:|---:|---:|---:|
| 74 | 886.73 | 64.30 | **64.18** | **64.18** | 63.83 |
| 109 | 622.00 | 67.84 | 69.84 | 69.84 | **66.00** |
| 151 | 451.87 | 66.62 | 73.90 | 73.91 | **67.52** |
| 192 | 363.13 | 70.26 | **71.14** | **71.14** | 69.20 |
| 243 | 284.06 | 70.95 | 82.24 | 82.24 | **71.02** |
| 295 | 238.89 | 78.11 | 81.76 | 81.76 | **79.92** |
| 346 | 199.74 | 78.21 | 88.85 | 88.86 | **78.24** |
| 398 | 171.85 | 59.86 | 65.99 | 65.99 | **58.10** |
| 499 | 139.25 | 46.12 | 50.07 | 50.07 | **46.92** |
| 601 | 117.76 | 39.01 | 45.98 | 45.98 | **44.23** |
| 702 | 102.64 | 39.05 | 45.35 | 45.35 | **43.95** |
| 803 | 91.22 | 38.17 | 45.60 | 45.60 | **44.48** |

#### Mean absolute resistance error, Ω

| Rods | NEC-2 | OpenNEC | Antsolve |
|---|---:|---:|---:|
| Infinite plane, all twelve | 13.94 | 13.94 | **13.46** |
| Square, all twelve | 5.55 | 5.56 | **2.10** |
| Square, six shortest | 4.20 | 4.20 | **1.02** |
| Square, four longest | 6.16 | 6.16 | **4.31** |

Each wire program missed the 1% power check on ten finer grids. Mean absolute reactance was 4.53 Ω for both wire grids and 5.39 Ω for Antsolve. [Predict resonance from the dimensions](#resonance-of-a-rod-on-a-square-screen).

### Resonance of a rod on a square screen

Mann tested twelve 6.35 mm diameter rods on a 1.22 m square sheet. He reported twice the monopole resistance where reactance crossed zero.

| Solver | Model |
|---|---|
| NEC-2 and OpenNEC | A wire rod meets a grid. All solvers find the rising zero of reactance from dimensions alone. |
| Antsolve | A tube joins a sheet. The drive spans the same length as on the wire. All models omit the BNC connector. |

#### Resonant frequency, MHz

| Height, mm | Measured | NEC-2 | OpenNEC | Antsolve |
|---|---:|---:|---:|---:|
| 74 | 886.73 | **913.78** | **913.78** | 917.40 |
| 109 | 622.00 | **627.72** | **627.72** | 629.21 |
| 151 | 451.87 | **453.83** | **453.83** | 454.42 |
| 192 | 363.13 | **364.97** | **364.97** | 365.49 |
| 243 | 284.06 | 287.54 | 287.54 | **285.87** |
| 295 | 238.89 | 240.35 | 240.35 | **240.25** |
| 346 | 199.74 | **200.00** | **200.00** | 199.02 |
| 398 | 171.85 | **172.00** | **172.00** | 172.79 |
| 499 | 139.25 | **139.49** | **139.49** | 140.12 |
| 601 | 117.76 | **117.70** | **117.70** | 118.09 |
| 702 | 102.64 | 102.09 | 102.09 | **102.36** |
| 803 | 91.22 | 90.26 | 90.26 | **90.45** |

#### Resistance at resonance, Ω

| Height, mm | Measured | NEC-2 | OpenNEC | Antsolve |
|---|---:|---:|---:|---:|
| 74 | 64.30 | 71.97 | 71.97 | **71.37** |
| 109 | 67.84 | 72.64 | 72.64 | **68.90** |
| 151 | 66.62 | 75.36 | 75.36 | **69.11** |
| 192 | 70.26 | 72.28 | 72.28 | **70.40** |
| 243 | 70.95 | 86.87 | 86.87 | **73.25** |
| 295 | 78.11 | 82.79 | 82.79 | **80.66** |
| 346 | 78.21 | 89.38 | 89.38 | **76.86** |
| 398 | 59.86 | 66.31 | 66.31 | **59.79** |
| 499 | 46.12 | 50.49 | 50.49 | **48.25** |
| 601 | 39.01 | 45.88 | 45.88 | **44.75** |
| 702 | 39.05 | 44.35 | 44.35 | **43.47** |
| 803 | 38.17 | 43.68 | 43.68 | **43.03** |

#### Mean absolute errors and numerical checks · all twelve rods

| Quantity | NEC-2 | OpenNEC | Antsolve |
|---|---:|---:|---:|
| Resonant frequency, % | **0.73** | **0.73** | 0.83 |
| Resistance at own resonance, Ω | 6.96 | 6.96 | **2.85** |
| Mesh shift over 0.25% | 4 / 12 | 4 / 12 | 0 / 12 |
| Largest mesh shift, % | 0.81 | 0.81 | 0.08 |
| Power discrepancy over 1% | 10 / 12 | 10 / 12 | 0 / 12 |
| Largest power discrepancy, % | 9.96 | 9.97 | <0.01 |

Each solver gives resistance at its own frequency. [The original comparison](#12-rod-resistance-above-a-finite-metal-screen) supplies the measured frequency. We score all finer meshes, including those that failed checks. [Rod lengths at a target frequency](#rod-cuts-for-a-target-resonance).

### Rod cuts for a target resonance

Mann measured the [same twelve rods](#resonance-of-a-rod-on-a-square-screen) on a 1.22 m square screen. We use each measured resonance as a design target and compare the proposed length with the original nominal cut.

| Solver | Model |
|---|---|
| NEC-2 and OpenNEC | Vary the rod length above the driven segment. Keep the grid and drive fixed. |
| Antsolve | Stretch the middle of the tube. Each solver verifies zero reactance at its cut. |

| Target, MHz | Nominal, mm | NEC-2, mm | OpenNEC, mm | Antsolve, mm |
|---|---:|---:|---:|---:|
| 886.73 | 74 | **76.54** | **76.54** | 76.84 |
| 622.00 | 109 | **110.12** | **110.12** | 110.43 |
| 451.87 | 151 | **151.68** | **151.68** | 151.89 |
| 363.13 | 192 | **193.11** | **193.11** | 193.37 |
| 284.06 | 243 | 245.54 | 245.54 | **244.58** |
| 238.89 | 295 | 297.01 | 297.01 | **296.67** |
| 199.74 | 346 | **346.36** | **346.36** | 344.89 |
| 171.85 | 398 | **398.36** | **398.36** | 400.30 |
| 139.25 | 499 | **499.94** | **499.94** | 502.38 |
| 117.76 | 601 | **600.66** | **600.66** | 602.84 |
| 102.64 | 702 | 697.92 | 697.92 | **699.90** |
| 91.22 | 803 | 793.79 | 793.79 | **795.65** |

| All twelve rods | NEC-2 | OpenNEC | Antsolve |
|---|---:|---:|---:|
| Mean absolute cut error, mm | **2.11** | **2.11** | 2.32 |
| Mesh shift over 1 mm | 2 / 12 | 2 / 12 | 0 / 12 |
| Power discrepancy over 1% | 12 / 12 | 12 / 12 | 0 / 12 |

Within the reported ±1 mm tolerance, Antsolve’s mean absolute error could be 0.27 mm below or 0.33 mm above either wire grid’s. The nominal ranking can reverse.

#### Feed sensitivity at 886.73 MHz · Antsolve, twice the monopole impedance

| Ω | Measured | 76.84 mm rod | Flush feed | 3.175 mm pin | 6.350 mm pin |
|---|---:|---:|---:|---:|---:|
| R | 64.30 | 72.01 | 63.41 | 63.08 | 64.47 |
| X | 0.00 | 0.00 | −16.41 | −7.83 | 2.92 |

The longer rod uses a voltage band. The last three models keep the tip at 74 mm and use a flush 3.175 mm radius pin or two exposed lengths of a 0.794 mm radius pin. Actual pin dimensions are unknown.

### Sources

[Mann, University of York (1993), table 2.3 and cutting tolerance](https://etheses.whiterose.ac.uk/id/eprint/21047/1/333712.pdf#page=100)

[Back to overview](#overview) · [Finite screens](bond.md#choose-the-return-conductor)

## 13. Dipoles above two calibration liquids

### Experimental setup

SPEAG tested three dipoles of nominal length 161, 149 and 51.5 mm in increasing frequency order. Each dipole stayed in place for both liquid recipes, called “head” and “body.”

![A horizontal dipole sits the same distance from the liquid in both models. In Antsolve a 2 mm wall touches the liquid. NEC-2 and OpenNEC fill this space with air.](figures/validation-calibration-tank.svg)

The axis-to-liquid distance h was 15 mm at 835 and 900 MHz and 10 mm at 2450 MHz. Wall detail enlarged.

| Solver | Model |
|---|---|
| NEC-2 and OpenNEC | The [GN 2 ground input](https://www.nec2.org/part_3/cards/gn.html) takes the measured permittivity and conductivity. Each 3.6 mm diameter dipole has 25 graded wire segments and a 2 mm drive. |
| Antsolve | Open-ended round tubes with the same 2 mm drive. A 2 mm tank wall of assumed relative permittivity 3.7 touches the liquid. All models omit tank edges, feed hardware and end tuning. |

### Measurements and predictions

#### Complex feed impedance, Ω

| MHz | Liquid | Measured | NEC-2 | OpenNEC | Antsolve |
|---|---|---:|---:|---:|---:|
| 835 | Head | 52.39 − j2.06 | 42.47 − j6.86 | 42.47 − j6.86 | **47.16 − j0.55** |
| 835 | Body | 47.44 − j3.79 | 39.09 − j8.89 | 39.09 − j8.90 | **43.44 − j2.76** |
| 900 | Head | 50.78 − j1.99 | 41.31 − j6.98 | 41.31 − j6.98 | **45.74 − j1.31** |
| 900 | Body | 47.25 − j3.13 | 37.81 − j8.75 | 37.81 − j8.75 | **41.89 − j3.22** |
| 2450 | Head | 53.39 + j3.71 | 39.64 − j1.70 | 39.64 − j1.70 | **40.53 − j2.89** |
| 2450 | Body | 50.12 + j5.33 | 36.82 − j1.20 | 36.82 − j1.20 | **37.59 − j2.41** |

#### Impedance change from head to body liquid, Ω

| Frequency, MHz | Measured | NEC-2 | OpenNEC | Antsolve |
|---|---:|---:|---:|---:|
| 835 | −4.95 − j1.73 | −3.38 − j2.03 | −3.38 − j2.03 | **−3.73 − j2.21** |
| 900 | −3.53 − j1.14 | **−3.50 − j1.76** | −3.50 − j1.77 | −3.85 − j1.91 |
| 2450 | −3.26 + j1.62 | −2.82 + j0.50 | −2.82 + j0.50 | **−2.94 + j0.48** |

The mean errors across the six impedances were 12.01, 12.01 and 8.20 Ω in solver order. [See the wall and mesh checks](#liquid-properties-and-sensitivity-checks).

### Liquid properties and sensitivity checks

For the [six dipole readings](#13-dipoles-above-two-calibration-liquids), h is the axis-to-liquid distance. The last two columns list measured relative permittivity and conductivity in S/m for the two liquid recipes.

| MHz | Length, mm | h, mm | Head, εᵣ / σ | Body, εᵣ / σ |
|---|---:|---:|---:|---:|
| 835 | 161 | 15 | 40.8 / 0.94 | 54.0 / 1.01 |
| 900 | 149 | 15 | 40.9 / 0.96 | 54.6 / 1.04 |
| 2450 | 51.5 | 10 | 37.9 / 1.85 | 50.5 / 2.01 |

#### Mean absolute impedance error for the two liquids at each frequency, Ω

| Frequency | NEC-2 | OpenNEC | Antsolve |
|---|---:|---:|---:|
| 835 MHz | 10.40 | 10.40 | **4.78** |
| 900 MHz | 10.84 | 10.84 | **5.22** |
| 2450 MHz | 14.80 | 14.80 | **14.59** |

The original wire models averaged 12.01 Ω in NEC-2 and 13.75 Ω in Antsolve. Uniform arm segments gave 20.97 and 13.68 Ω. With the round tubes fixed, Antsolve averaged 13.71 Ω without the wall and 8.20 Ω with it. The liquid-change error fell from 1.39 to 1.11 Ω. The wall permittivity is an assumption.

Moving the feed plane along an ideal 50 Ω line preserves reflection magnitude. At 2450 MHz, even independent shifts leave the two Antsolve errors at or above 6.76 Ω and 9.04 Ω.

### Sources

SPEAG calibration certificates (2013) · [835 MHz](https://dlcdnet.asus.com/pub/ASUS/EeePAD/ME581C/Cer_CE_K015.pdf#page=53) · [900 MHz](https://dlcdnet.asus.com/pub/ASUS/EeePAD/ME581C/Cer_CE_K015.pdf#page=62) · [2450 MHz](https://dlcdnet.asus.com/pub/ASUS/EeePAD/ME581C/Cer_CE_K015.pdf#page=87)

[Back to overview](#overview) · [The wall and liquid model](material-interfaces.md#an-infinite-wall-in-contact-with-a-liquid)

## 14. Dipole beside a dielectric sphere

### Experimental setup

Rolly et al. measured the E-plane pattern of two 9 mm dipole arms next to a 19 mm sphere with εᵣ = 6. The distance from the feed center to the sphere surface was 5, 10 or 20 mm.

| Solver | Model |
|---|---|
| NEC-2 and OpenNEC | Bare dipole controls. Neither wire program accepts the finite sphere. The assumed wire radius is 0.5 mm and the center drive is 2 mm. |
| Antsolve | A round dipole coupled to a lossless sphere of the stated volume. The same drive and radius are used. All models omit the connector and foam support. |

### Measurements and predictions

<picture>
  <source media="(max-width: 720px)" srcset="figures/sphere-beam-narrow.svg">
  <img src="figures/sphere-beam.svg" alt="At a gap of 10 mm the main lobe faces toward the sphere at 8.70 GHz and away at 9.74 GHz.">
</picture>

Gap 10 mm. Radius is relative power. The table uses the separate dB map.

#### Axial level toward the sphere minus level away, dB

| GHz | Gap, mm | Measured | NEC-2 | OpenNEC | Antsolve | Published |
|---|---:|---:|---:|---:|---:|---:|
| 8.70 | 5 | +4.7 | 0.0ᶜ | 0.0ᶜ | +0.6 | **+1.4** |
| 8.70 | 10 | ≥ +14.5 | 0.0ᶜ | 0.0ᶜ | +10.7 | +13.4 |
| 8.70 | 20 | +1.6 | 0.0ᶜ | 0.0ᶜ | −2.8 | **−2.3** |
| 9.74 | 5 | −8.2 | 0.0ᶜ | 0.0ᶜ | **−7.7** | −5.6 |
| 9.74 | 10 | −7.0 | 0.0ᶜ | 0.0ᶜ | **−9.1** | **−9.1** |
| 9.74 | 20 | +0.7 | 0.0ᶜ | 0.0ᶜ | **+0.5** | **+0.9** |

Positive favors the sphere. The −15 dB plot floor limits one reading. At 8.70 GHz the published bare dipole already favored that side by 1.50 dB. At 20 mm the measured change of 0.14 dB is below plot precision.

### Reading the polar plots

For the [dipole and sphere](#14-dipole-beside-a-dielectric-sphere), reading polar radius as relative power gave 0.41 dB mean error against 38 points on the published dB map. Reading it as amplitude gave 3.30 dB. At 10 mm and 8.70 GHz, increasing εᵣ from 6.0 to 6.3 shifted the peak by 62°.

### Sources

[Rolly et al., Scientific Reports (2013), figure 1](https://www.nature.com/articles/srep03063.pdf#page=2) · [Polar plot](https://www.nature.com/articles/srep03063.pdf#page=4) · [Measured and published dB maps](https://arxiv.org/pdf/1309.6286#page=5)

[Back to overview](#overview) · [The change in beam direction](accuracy.md#can-a-nearby-object-reverse-the-beam)

## 15. Wire loop with a dielectric block

### Experimental setup

Tulyathan measured a half-loop on a 4 ft square aluminum sheet with and without a centered block. The full loop, including its image, had a perimeter of 12.09 inches.

![Metal half-loop and centered block on a conducting sheet. In the full loop the split specimen has PTFE on the left and HiK on the feed side.](figures/validation-loaded-loop.svg)

The full block is 2.36 in wide, 1.02 in deep and 2.60 in high. The drive is 3.175 mm wide.

| Solver | Model |
|---|---|
| NEC-2 and OpenNEC | Both model the closed loop of 0.8128 mm wire. Both omit the block, so resonance stays fixed. |
| Antsolve | Round wire with smooth bends. The split block has two lossless halves sharing a face, with HiK nearest the feed. |

### Measurements and predictions

#### Resonance decrease relative to the empty loop, %

| Material | Measured | NEC-2 | OpenNEC | Antsolve | Tulyathan |
|---|---:|---:|---:|---:|---:|
| PTFE, εᵣ = 2.1 | 1.52 | 0.00ᶜ | 0.00ᶜ | 2.52 | **2.03** |
| Eccoflo-HiK, εᵣ = 10 | 9.38 | 0.00ᶜ | 0.00ᶜ | **9.59** | 10.93 |
| PTFE + HiK | 6.66 | 0.00ᶜ | 0.00ᶜ | 6.39 | — |

#### Conductance at a measured point near each peak, mS

| Material | Measured | NEC-2 | OpenNEC | Antsolve |
|---|---:|---:|---:|---:|
| Empty | 7.20 | 7.60 | 7.60 | **7.55** |
| PTFE | 8.87 | 6.98ᶜ | 6.98ᶜ | 9.67 |
| Eccoflo-HiK | 23.48 | 2.91ᶜ | 2.91ᶜ | 28.07 |
| PTFE + HiK | 17.65 | — | — | 17.22 |

The overview gives the mean absolute error in resonance shift for the two uniform blocks. For the split block, Antsolve predicts a susceptance of +5.09 mS at the frequency where the measured susceptance is zero. The predicted zero occurs at a 1.1% higher frequency.

### Sources

[P. Tulyathan, Ohio State University (1976), apparatus](https://etd.ohiolink.edu/acprod/odb_etd/ws/send_file/send?accession=osu1751460070493946&disposition=inline#page=19) · [PTFE](https://etd.ohiolink.edu/acprod/odb_etd/ws/send_file/send?accession=osu1751460070493946&disposition=inline#page=23) · [Eccoflo-HiK](https://etd.ohiolink.edu/acprod/odb_etd/ws/send_file/send?accession=osu1751460070493946&disposition=inline#page=25) · [Split](https://etd.ohiolink.edu/acprod/odb_etd/ws/send_file/send?accession=osu1751460070493946&disposition=inline#page=27)

[Back to overview](#overview) · [Model two materials in contact](material-interfaces.md)

## 16. Scattering from a polyethylene cube

### Experimental setup

Eyraud et al. illuminated a 79.9 mm polyethylene cube at 2 GHz. The receiver measured the original and perpendicular polarizations from −130° to +130°. There was no antenna or feed on the cube.

| Solver | Model |
|---|---|
| NEC-2 and OpenNEC | No corresponding finite dielectric model. Removing the cube would remove the entire scatterer, so no control values are reported. |
| Antsolve | A plane wave drives the dielectric matrix directly. Each face has 8 × 8 cells split into triangles. We used measured εᵣ = 2.30 and fitted no scale or angle. |

### Measurements and predictions

<picture>
  <source media="(max-width: 720px)" srcset="figures/cube-scattering-narrow.svg">
  <img src="figures/cube-scattering.svg" alt="Measured and modeled radar cross sections for two cuts. The minima in the perpendicular polarization differ in direction by about ten degrees.">
</picture>

Values in dB relative to 1 m². CDM is the authors’ coupled dipole model.

#### Radar cross section at a receiver angle of 0°, dBsm

| Incidence / rotation | Measured | NEC-2 | OpenNEC | Antsolve | CDM |
|---|---:|---:|---:|---:|---:|
| Co-polar, 90° / 0° | −10.14 | — | — | −10.45 | **−10.23** |
| Co-polar, 30° / −45° | −19.02 | — | — | **−18.24** | −17.99 |

| Mean absolute error, dB | NEC-2 | OpenNEC | Antsolve | CDM |
|---|---:|---:|---:|---:|
| Co-polar, 90° / 0° (27) | — | — | 0.65 | **0.45** |
| Co-polar, 30° / −45° (27) | — | — | **0.92** | 0.96 |
| Cross-polar, 30° / −45° (25) | — | — | **1.80** | 1.97 |
| Cross-polar, all samples (27) | — | — | ≥ 2.94 | ≥ 3.15 |

The last two rows use the same cut. At −10° the measured signal was below −50 dBsm. At 0° both models were below that floor and the measurement was −31.95 dBsm. Including both points gives lower bounds.

### Sources

[C. Eyraud et al., Radio Science 43 (2008), RS4018, table 1 and figures 6–8](https://www.fresnel.fr/perso/chaumet/articlepdf/Eyraud_RS_08.pdf#page=6)

[Back to overview](#overview) · [How the dielectric model works](dielectrics.md#what-the-calculation-represents)

## 17. 125 mm monopole on four copper disks

### Experimental setup

Hynes and Vaughan measured a 0.5 mm radius rod at 599.6 MHz in an anechoic chamber. A coaxial cable fed it through a 0.8 mm copper disk. We used a positive phase correction for the reported cable offsets.

![The central rod meets the disk at a coaxial opening. The square wire grid has smaller cells near the rod and a stepped rim around the circular outline.](figures/validation-disk-grid.svg)

| Solver | Model |
|---|---|
| NEC-2 and OpenNEC | A 15-segment rod with a base drive. A connected square wire grid approximates the disk. The grid follows the circular edge in steps. |
| Antsolve | A round rod and a thin metal disk with a flush coaxial feed. We assumed pin and shield radii of 0.625 and 2.095 mm and a lossless fill with εᵣ = 2.1. |

### Measurements and predictions

#### Input impedance at the feed, Ω

| Disk radius, mm | Measured | NEC-2 | OpenNEC | Antsolve |
|---|---:|---:|---:|---:|
| 100 | 23.00 + j10.94 | 25.50 + j14.25 | 25.50 + j14.25 | **23.64 + j12.29** |
| 187 | 34.18 + j35.37 | 40.10 + j40.81 | 40.10 + j40.81 | **33.90 + j34.60** |
| 300 | 54.20 + j21.98 | 58.67 + j15.35 | 58.67 + j15.35 | **52.39 + j19.06** |
| 450 | 38.90 + j29.16 | 48.91 + j33.93 | 48.91 + j33.93 | **38.76 + j28.57** |

Mean errors were 7.81 Ω for NEC-2, 7.82 Ω for OpenNEC and **1.59 Ω** for Antsolve. We knew these four measurements before calculating the [other 14 configurations](#18-monopoles-of-varying-length-and-radius).

#### Same wire grid in all three solvers, 100 mm disk radius

| Segments | Test | Reference | NEC-2 | OpenNEC | Antsolve wire |
|---|---|---:|---:|---:|---:|
| 191 | Z, Ω | 23.00 + j10.94 | 26.25 + j15.76 | 26.25 + j15.76 | **24.08 + j16.59** |
| 191 | Power, % | 100.000 | 91.091 | 91.088 | **100.005** |
| 319 | Z, Ω | 23.00 + j10.94 | 25.50 + j14.25 | 25.50 + j14.25 | **23.79 + j14.96** |
| 319 | Power, % | 100.000 | 92.809 | 92.808 | **99.996** |

Reference values are measured impedance and the 100% ratio of radiated to accepted power for lossless wires. Antsolve warns about close conductors. Its finer grid balances power but gives 4.01 Ω excess reactance. The disk model also changes the feed.

### Sources

[Hynes and Vaughan (2024), Table 2 and Fig. 8](https://doi.org/10.1029/2024RS008068) · [Analyzer data and offsets](https://doi.org/10.17605/OSF.IO/PKE4B)

[Back to overview](#overview) · [Where to measure impedance](coaxial-feed.md#specify-the-reference-plane)

## 18. Monopoles of varying length and radius

### Experimental setup

In the same chamber study, Hynes and Vaughan varied the rod and the copper disk. We saved all predictions for these 14 configurations before reading their analyzer traces. The paper and the four 125 mm results were already known.

| Solver | Model |
|---|---|
| NEC-2 and OpenNEC | A base drive on a 15-segment rod and a finite wire grid. We specified two grids per disk in advance and used the finer one throughout. |
| Antsolve | A circular conducting disk with the same coaxial feed used for [the 125 mm rod](#17-125-mm-monopole-on-four-copper-disks). The calculation uses the stated dimensions without adjusting the rod length or feed to the data. |

### Measurements and predictions

#### Magnitude of 50 Ω reflection at the published frequency

All dimensions are in mm. We interpolated complex reflection before taking its magnitude. A matched lossless cable changes phase while preserving this quantity.

| MHz | Rod radius | Length | Disk radius | Measured | NEC-2 | OpenNEC | Antsolve |
|---|---:|---:|---:|---:|---:|---:|---:|
| 599.6 | 0.5 | 115 | 100 | 0.5538 | 0.5319 | 0.5319 | **0.5567** |
| 599.6 | 0.5 | 130 | 100 | 0.4662 | **0.4679** | **0.4679** | 0.4612 |
| 599.6 | 0.5 | 115 | 187 | 0.3292 | 0.2434 | 0.2434 | **0.3397** |
| 599.6 | 0.5 | 130 | 187 | 0.5421 | 0.5552 | 0.5552 | **0.5392** |
| 599.6 | 0.5 | 115 | 300 | 0.2088 | 0.2361 | 0.2361 | **0.2129** |
| 599.6 | 0.5 | 130 | 300 | 0.3579 | 0.3151 | 0.3151 | **0.3324** |
| 599.6 | 0.5 | 115 | 450 | 0.2874 | 0.1694 | 0.1694 | **0.2901** |
| 599.6 | 0.5 | 130 | 450 | 0.4667 | **0.4708** | **0.4708** | 0.4607 |
| 855.6 | 0.35 | 80.5 | 450 | 0.2891 | 0.2437 | 0.2437 | **0.3059** |
| 855.6 | 0.35 | 87.5 | 450 | 0.2751 | 0.2533 | 0.2533 | **0.2565** |
| 855.6 | 0.35 | 91 | 450 | 0.3907 | 0.4094 | 0.4094 | **0.3918** |
| 1199.2 | 0.25 | 57.5 | 450 | 0.2490 | **0.2250** | **0.2250** | 0.2894 |
| 1199.2 | 0.25 | 62.5 | 450 | 0.2822 | 0.2557 | 0.2557 | **0.2648** |
| 1199.2 | 0.25 | 65 | 450 | 0.3952 | 0.4112 | 0.4112 | **0.4011** |

#### Mean absolute error across 14 configurations

NEC-2 and OpenNEC each averaged 0.0334 and Antsolve averaged **0.0114**. On the three thinnest rods the errors were closer, 0.0222 versus 0.0212. Antsolve’s largest error was 0.0404 on the 57.5 mm rod.

The lossless wire grids in the table radiate only 79–93% of input power. Both wire programs miss the 1% tolerance on both grids in every case. Antsolve’s disk calculation balances power within 0.001%. Refinement changes its predicted magnitude by less than 0.000007.

### Sources

[Hynes and Vaughan (2024), Table 2 and Fig. 8](https://doi.org/10.1029/2024RS008068) · [Analyzer data and offsets](https://doi.org/10.17605/OSF.IO/PKE4B)

[Back to overview](#overview) · [How the predictions were checked](accuracy.md#monopoles-on-copper-disks)

## 19. Currents on two parallel rods

### Experimental setup

At 300 MHz Morita and Faflick measured current magnitude and phase on rods 6.35 mm in diameter, 40 mm apart. They moved a loop along a slot, then swapped the feed and short to read the other rod. We combined the two complex readings at five heights per pair before taking magnitudes.

![Left rod driven, right rod grounded. The folded pair also joins the tips. Use upward complex currents for the half-sum and half-difference.](figures/validation-parallel-rods.svg)

| Solver | Model |
|---|---|
| NEC-2 and OpenNEC | Thin wires above a perfect plane by reflection. A 20 mm source in the full image gives 1 V above the plane. We interpolate between segment centers. |
| Antsolve | Smooth tubes with the same drive. We integrate current around each rod. The folded pair has rounded corners of radius 6.35 mm. |

### Measurements and predictions

#### Common current per rod, mA/V

| Pair | Height, mm | Measured | NEC-2 | OpenNEC | Antsolve |
|---|---:|---:|---:|---:|---:|
| Open, 250 mm | 39.8 | 6.77 | 4.90 | 4.90 | **4.99** |
| Open, 250 mm | 79.6 | 6.56 | 4.69 | 4.69 | **4.77** |
| Open, 250 mm | 119.4 | 6.06 | 4.16 | 4.16 | **4.23** |
| Open, 250 mm | 159.2 | 4.77 | 3.35 | 3.35 | **3.39** |
| Open, 250 mm | 198.9 | 3.49 | 2.27 | 2.27 | **2.28** |
| Open, 500 mm | 79.6 | 0.74 | **0.64** | **0.64** | **0.64** |
| Open, 500 mm | 159.2 | 1.11 | **1.05** | **1.05** | **1.05** |
| Open, 500 mm | 238.7 | 1.41 | **1.35** | **1.35** | **1.35** |
| Open, 500 mm | 318.3 | 1.47 | **1.35** | **1.35** | 1.34 |
| Open, 500 mm | 397.9 | 1.05 | **1.02** | **1.02** | 1.00 |
| Folded, 250 mm | 39.8 | 5.41 | 4.34 | 4.34 | **4.35** |
| Folded, 250 mm | 79.6 | 5.35 | 4.22 | 4.22 | **4.23** |
| Folded, 250 mm | 119.4 | 4.88 | 3.81 | 3.81 | **3.82** |
| Folded, 250 mm | 159.2 | 3.99 | 3.14 | 3.14 | **3.15** |
| Folded, 250 mm | 198.9 | 2.78 | **2.23** | **2.23** | **2.23** |

All three models fall below all 15 readings. Their mean errors differ by only 0.02 mA/V. Moving the graph readings by three pixels can change the inferred short-pair current by up to 1.79 mA/V. [See the differential current and probe check](#differential-current-and-probe-response).

### Differential current and probe response

The same [three pairs of rods](#19-currents-on-two-parallel-rods) give the differential current. Take half the difference between the complex currents, both referenced upward. Heights are above the screen.

#### Differential current, mA/V

| Pair | Height, mm | Measured | NEC-2 | OpenNEC | Antsolve |
|---|---:|---:|---:|---:|---:|
| Open, 250 mm | 39.8 | 41.95 | **48.57** | **48.57** | 55.70 |
| Open, 250 mm | 79.6 | 39.36 | **44.83** | **44.83** | 51.28 |
| Open, 250 mm | 119.4 | 33.50 | **38.25** | **38.25** | 43.63 |
| Open, 250 mm | 159.2 | 25.55 | 29.26 | **29.25** | 33.22 |
| Open, 250 mm | 198.9 | 16.60 | **18.35** | **18.35** | 20.64 |
| Open, 500 mm | 79.6 | 2.10 | 1.36 | 1.36 | **1.39** |
| Open, 500 mm | 159.2 | 3.66 | 2.65 | 2.65 | **2.67** |
| Open, 500 mm | 238.7 | 4.29 | 3.27 | 3.27 | **3.28** |
| Open, 500 mm | 318.3 | 4.06 | **3.08** | **3.08** | **3.08** |
| Open, 500 mm | 397.9 | 2.92 | **2.14** | **2.14** | 2.12 |
| Folded, 250 mm | 39.8 | 0.94 | 0.53 | 0.53 | **0.55** |
| Folded, 250 mm | 79.6 | 1.87 | 1.35 | 1.35 | **1.37** |
| Folded, 250 mm | 119.4 | 2.80 | 2.06 | 2.06 | **2.08** |
| Folded, 250 mm | 159.2 | 3.53 | 2.63 | 2.63 | **2.65** |
| Folded, 250 mm | 198.9 | 4.06 | 3.04 | 3.04 | **3.06** |

| Mean absolute error, mA/V | NEC-2 | OpenNEC | Antsolve |
|---|---:|---:|---:|
| Common per rod | 0.89 | 0.89 | **0.87** |
| Differential | **2.03** | **2.03** | 3.70 |

For the short open pair the measured input impedance magnitude was 21.8 Ω. Antsolve gives 17.08 Ω, so it draws more current per volt. At 39.8 mm, dividing by the respective input currents gives 0.915 measured and 0.952 in Antsolve.

#### Pickup orientation on the short open pair

A 2 × 5 mm loop samples the magnetic field on one side of the rod. We used the finer Antsolve solution and changed only the loop bearing. Each pair of signals uses the same calibration to the calculated feed current.

| Observation at 39.8 mm | Common | Differential |
|---|---:|---:|
| Published traces | 6.77 | 41.95 |
| Metal current around the rod | 4.97 | 53.83 |
| Loop facing the other rod | 3.48 | 54.45 |
| Loop facing sideways | 5.11 | 53.74 |
| Loop facing away | 6.65 | 53.02 |

Values in mA/V. The original bearing is unknown. These three orientations test sensitivity and receive no rank. The differential current stays high in all three.

### Sources

[Morita & Faflick (1951)](https://www.worldradiohistory.com/Archive-IRE/50s/IRE-1951-12.pdf#page=139) · Figs. 3, 5 and 8 · pp. 1561–1565 · [Morita (1950), probe](https://www.worldradiohistory.com/Archive-IRE/50s/IRE-1950-08.pdf#page=84)

[Back to overview](#overview) · [Common and differential currents](accuracy.md#current-on-parallel-rods)

## Measurement and scoring methods

Some measurements come from digitized graphs. Extra digits preserve the calculation. They do not establish measurement precision. Readings from one fixture can share systematic errors.

For ordinary wires the Fortran NEC2DX reference and OpenNEC test the field at segment centers. Antsolve weights the field along each wire with its current basis functions.

Bold marks the closest result at the displayed precision. For Z = R + jX or Y = G + jB we use the distance in the complex plane. We calculate averages from unrounded data.

Controls (ᶜ) and bounds have no rank. LD 7 counts as insulation. “Published” identifies the authors’ predictions.

### Reproduce the tables

The [print edition](Antsolve-antenna-accuracy.pdf) and this page use the December 2026 results from [revision 3ff7284](https://github.com/physicsrob/antsolve/tree/3ff7284719daa5f3be391dd0d52d8e257b1361d7). The [archived build instructions](https://github.com/physicsrob/antsolve/blob/3ff7284719daa5f3be391dd0d52d8e257b1361d7/research/validation/publication/README.md) describe the data files and checks.

From a checkout of that revision, run the following command to regenerate the full and abbreviated HTML reports and their CSV tables from recorded results.

```sh
python -S -m research.validation.publication --html-only
```

Antsolve is independent of Lawrence Livermore National Laboratory.

[Back to overview](#overview) · [Documentation](README.md) · [Antsolve](../README.md)
