# Resonance and cut length on a square conducting sheet

## Experimental setup

[Mann, University of York, Table 2.3](https://etheses.whiterose.ac.uk/id/eprint/21047/1/333712.pdf#page=100)
reports twelve 6.35 mm diameter monopoles at the center of a 1.22 m
square aluminium sheet. A network analyzer measured each rod through
a BNC connector under the sheet. A polynomial fit to the measured
reactance located resonance. The rods had a 1 mm cut tolerance.

The [earlier comparison](../square/README.md) gave each solver the
measured frequencies and tested the impedance. Here the first calculation
takes only the physical dimensions and **predicts the frequency**. A
second calculation takes the measured frequency as a design target and
finds the rod length each solver would recommend. These are two uses
of the same published measurements. The data were already known when
we [specified the searches](protocol.md).

## Models

* **NEC-2 and OpenNEC** connect a vertical wire to a square grid of
  wires, with smaller cells at the foot. The first segment carries
  the source. Both programs use the original wire kernel.
* **Antsolve** joins an open-ended conducting tube to the continuous
  square sheet around the full rim of its base. A uniform axial
  electric field drives the same length of rod as in the wire models.

All three use a finite screen with free space on both sides. They omit
the connector, cable and metal loss. Mesh connectivity and source width stay
fixed through each search. We check the rising reactance zero with a
direct field solution and an opposite sign within 0.02% of the answer.
The [method](method.md) describes the two meshes and numerical checks.

## Frequency from dimensions

**Measured and predicted series resonances, MHz.** Bold marks the
closest displayed prediction. NEC-2 and OpenNEC agree to this precision.

| Rod (mm) | Measured | NEC-2 | OpenNEC | Antsolve |
|---:|---:|---:|---:|---:|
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

**Errors across all twelve rods.** The first two rows use the absolute
difference divided by the measured frequency. Every resistance is twice
the monopole value, following Mann. The last two rows use the same
measured resistance at resonance. The calculation frequency changes.

| Quantity | NEC-2 | OpenNEC | Antsolve |
|---|---:|---:|---:|
| Mean absolute frequency error | **0.73%** | **0.73%** | 0.83% |
| Largest absolute frequency error | **3.05%** | **3.05%** | 3.46% |
| Mean absolute resistance error at predicted resonance | 6.96 Ω | 6.96 Ω | **2.85 Ω** |
| Mean absolute resistance error at supplied measured frequency | 5.55 Ω | 5.56 Ω | **2.10 Ω** |

The wire grids give the closer frequency on eight rods. Antsolve gives
the lower average resistance error with either frequency convention.
For the 74 mm rod, Mann measured 64.30 Ω at 886.73 MHz. Antsolve gives
63.83 − j16.12 Ω at that frequency. Its own resonance is 917.40 MHz
and its resistance there is 71.37 Ω.

## Cut length for the measured frequency

**Proposed cuts, mm.** Each calculation starts from the original
rod and changes only its length. A new field solution at the target
frequency verifies the cut. Scaling every dimension by the frequency
ratio would also change the diameter, feed and screen. Bold marks the
closest displayed cut to Mann’s nominal length.

| Nominal (mm) | Target (MHz) | NEC-2 | OpenNEC | Antsolve |
|---:|---:|---:|---:|---:|
| 74 | 886.73 | **76.54** | **76.54** | 76.84 |
| 109 | 622.00 | **110.12** | **110.12** | 110.43 |
| 151 | 451.87 | **151.68** | **151.68** | 151.89 |
| 192 | 363.13 | **193.11** | **193.11** | 193.37 |
| 243 | 284.06 | 245.54 | 245.54 | **244.58** |
| 295 | 238.89 | 297.01 | 297.01 | **296.67** |
| 346 | 199.74 | **346.36** | **346.36** | 344.89 |
| 398 | 171.85 | **398.36** | **398.36** | 400.30 |
| 499 | 139.25 | **499.94** | **499.94** | 502.38 |
| 601 | 117.76 | **600.66** | **600.66** | 602.84 |
| 702 | 102.64 | 697.92 | 697.92 | **699.90** |
| 803 | 91.22 | 793.79 | 793.79 | **795.65** |

| Quantity | NEC-2 | OpenNEC | Antsolve |
|---|---:|---:|---:|
| Mean absolute difference from nominal | **2.11 mm** | **2.11 mm** | 2.32 mm |
| Largest absolute difference | 9.21 mm | 9.21 mm | **7.35 mm** |
| Outside the 1 mm cutting tolerance | **7/12** | **7/12** | 11/12 |

Mann gave nominal lengths with a tolerance of 1 mm. Allowing the
actual cut of each rod to vary within that tolerance can reverse
the ranking by mean absolute error. The [paired comparison](method.md#how-the-cutting-tolerance-affects-the-comparison)
ranges from Antsolve ahead by 0.27 mm to the wire grids ahead by
0.33 mm. It uses the same possible length for all three predictions
of each rod.

For the 74 mm specimen, the Antsolve cut of 76.84 mm brings the
reactance to zero at 886.73 MHz. It also raises resistance from
63.83 to 72.01 Ω. The measurement was 64.30 Ω. Changing length
alone in this model therefore misses the measured resistance by
7.71 Ω despite reaching the target frequency.

The [exposed pin controls](../feedstudy/york.md#exposed-center-pin)
keep the overall height at 74 mm and change the transition at the base.
The two modeled pin heights give opposite signs of reactance while
keeping resistance within 1.3 Ω of the measurement. These are
sensitivity calculations. The BNC dimensions on the actual apparatus
are unknown.

## Numerical checks

The [frequency comparison](comparison.csv) and
[cut comparison](cuts.csv) include all twelve rods for all three
solvers. Each entry uses the finer discretization, including cases
with a power discrepancy. The mesh and power checks below address
numerical reliability separately from agreement with the laboratory.

| Check at the predicted solutions | NEC-2 | OpenNEC | Antsolve |
|---|---:|---:|---:|
| Largest frequency change under refinement | 0.813% | 0.813% | **0.078%** |
| Largest cut change under refinement | 2.004 mm | 2.004 mm | **0.219 mm** |
| Power discrepancy over 1% at predicted frequency | 10/12 | 10/12 | **0/12** |
| Power discrepancy over 1% at proposed cut | 12/12 | 12/12 | **0/12** |

At 886.73 MHz both wire solvers recommend 76.54 mm and predict
radiated power about 2% above the input. Across the wire searches,
doubling the number of angular intervals changes the ratio by less
than 0.018 percentage points. For Antsolve, the largest relative
power discrepancy at any of the 24 scored solutions is below
3 × 10⁻¹⁰.

The [replay instructions](method.md#reproduce-from-a-checkout)
cover all 144 searches. The [frequency](frequency.csv) and
[length](length.csv) traces contain 842 new field calculations
and 72 starting points reused from the earlier impedance study.
