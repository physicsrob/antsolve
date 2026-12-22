# NEC-2 and Antsolve on the same measurements

The [expanded comparison](../expanded/README.md) adds OpenNEC, thick
cylinders, sleeves and separate material tests. The [accuracy guide](../../../docs/accuracy.md)
gives the main results. This [earlier CSV](comparisons.csv) keeps the
original two-solver calculations. Each row identifies its study, case,
quantity, units and Antsolve model. The 278 rows include multiple
observables, lengths and model variants from the same experiments.

For a scalar use the `_re` column. For a complex number use both `_re`
and `_im`. Blank cells mean the value does not apply. `G` and `B` are
conductance and susceptance. In the loop data `high` is the block with
relative permittivity 10. Filter to a single study, quantity and model
before averaging the `_abs_error` columns. For the feeder take the
square root of the mean squared error. The extra digits let a reader
repeat the arithmetic and carry no claim about measurement precision.

This page shows which results depend on the feed, mesh or interpretation
of a graph. [Check the comparisons offline](#reproduce-the-comparison)
using the saved numerical rows.

We used double-precision [Fortran NEC2DX](../../../compatibility/fortran/README.md)
and the public default solver. We kept the measured observable, frequency,
geometry, reference plane and requested wire cuts together wherever the
two methods allow it. Antsolve can refine a wire internally. The separate
surface and material calculations require a Python description.

This is a retrospective study. We knew the earlier Antsolve results, the
Yagi gains and the box comparison when we wrote the [comparison plan](plan.md).
The [controls](controls.md) followed the first comparisons. We report
every variant. For the guide we use gradual steps at a fixed feed for
the dipole range, vertical and liquids. That removes the abrupt length
change from all three without choosing a method or mesh for each reading.
The standard [NEC-2 modeling guidance](https://nec2.org/part_3/secii.html)
warns about some combinations of segment length and wire radius.

We average absolute differences in the reported units. For impedance
we average $|Z_{model}-Z_{measured}|$, retaining both resistance and
reactance. The same rule applies to admittance. The two-wire study uses
its original RMS distance in complex reflection. Multiple points along
one trace share the same hardware and potential systematic errors.
We have no overall score or estimated accuracy for a new antenna.

## Monopole on a box

[Bhattacharya, Long and Wilton](https://doi.org/10.1109/TAP.1987.1144172)
measured a 60 mm monopole of radius 0.8 mm on a 100 mm conducting cube.
The second mounting is 51.5 mm along a diagonal from the center of the
top. We used the [16 approximate readings](../../../compatibility/validation/evidence/box.csv)
from G. J. Burke, *NEC-5 Validation Manual*, LLNL-SM-791163 (2019),
Section 3.1, figures 3.1.3–4, printed page 33. These are the **measurement
curves**. Burke read them from the paper and we read his replot.
The [transcription notes](../../../compatibility/validation/README.md)
describe the two steps. Neither the instrument uncertainty nor the
first reading error is available. Both models replace the 780 mm
square ground plane with an infinite one.

Mean error in complex admittance, mS, over the same eight frequencies
from 1060 to 1340 MHz at each position. Each side wall has 11 × 11 cells.
The contact splits one cell on the top into four.

| Top | Rod cuts | Drive | NEC-2 center | Antsolve center | NEC-2 corner | Antsolve corner |
|---|---:|---:|---:|---:|---:|---:|
| 11 × 11 | 8 | 7.5 mm | 22.07 | 6.73 | 6.19 | 2.01 |
| 11 × 11 | 16 | 7.5 mm | 31.74 | 6.70 | 18.79 | 2.00 |
| 21 × 21 | 8 | 7.5 mm | 26.33 | 6.65 | 11.30 | 2.25 |
| 21 × 21 | 16 | 7.5 mm | 31.46 | 6.62 | 18.75 | 2.24 |
| 11 × 11 | 16 | 3.75 mm | 31.65 | 7.93 | 18.78 | 3.26 |
| 21 × 21 | 16 | 3.75 mm | 31.39 | 7.48 | 18.71 | 3.21 |

The first row uses [native NEC2DX](box-native.csv), averaging 14.13 mS
over both placements against [Antsolve's 4.37 mS](../../../experiments/solvers/default/evidence/box.csv).
All 16 native values agree with [Antsolve's NEC2 calculation](../../../experiments/solvers/validation/evidence/cube.csv)
within 0.001% in complex admittance. The remaining rows use the
compatibility calculation. The shorter drive changes the excitation.
The older `galerkin` rows in the historical CSV predate the integration
of spreading current. The current solver is labeled `default`.

![In-phase and reactive current for the center attachment with a one-volt drive.](../../../docs/figures/monopole-box.svg)

At 1140 MHz the centered configuration reads approximately 44.5 + j0 mS.
NEC2DX gives 20.55 + j23.14 and Antsolve 45.34 + j11.37 mS. The susceptance
bias survives refinement. In [three lossless controls](../../../experiments/solvers/default/evidence/box-power.csv)
across four discretizations the integrated radiation exceeded accepted
power by 1.53–4.73%. The [field reconstruction check](../../../experiments/physics/attachment/README.md)
traced the imbalance to the coupled solution. Accurate conductance alone
cannot establish efficiency.

## Two-wire feed

[Iizuka and King, 1962, table 1 and figure 1](https://nvlpubs.nist.gov/nistpubs/jres/66D/jresv66Dn6p775_A1b.pdf#page=2)
give the uncorrected apparent admittance of the assembly. We use case II,
brass tubes of diameter 6.36 mm, spaced 12.70 mm center to center.
Use the [original readings and reference plane](../../../experiments/lab/bench/README.md)
at 833.33 MHz and five electrical half-lengths from 1 to 3 radians.
For each experiment convert $Y$ to $\Gamma=(Y_c-Y)/(Y_c+Y)$ with
$Y_c=6.33$ mS. A complex error of 0.05 is the magnitude of the error
in reflected voltage for a unit incident wave.

[Both wire solvers](feeder.csv) use right-angle bends and a single
12.70 mm drive across the bottom of a 450 mm line. Fit the mean of
the two consistently oriented currents at every segment center 90 to
360 mm down the line to $A e^{jks}+B e^{-jks}$. At the plane through
the arms the voltage reflection is $-B/A$. The reported source impedance
450 mm away would answer a different question. The largest fit residual
was 0.62%. Restricting the fit to either overlapping 180 mm window
moved the inferred reflection by less than 0.005.

| Intervals per leg | NEC-2 RMS / peak | NEC-2 extended kernel RMS / peak | Antsolve wires RMS / peak |
|---:|---:|---:|---:|
| 24 | 0.163 / 0.226 | 0.163 / 0.216 | 0.112 / 0.146 |
| 36 | 0.147 / 0.218 | 0.146 / 0.206 | 0.112 / 0.146 |
| 45 | 0.141 / 0.214 | 0.139 / 0.200 | 0.112 / 0.146 |

Our main comparison uses 36 intervals per leg, each about the length
of the bridge. Both ordinary wire approximations are strained at this
spacing. Antsolve warns about current crowding. We keep the warning.

The [rounded tube model](../../../experiments/lab/bench/model.py)
uses 4.77 mm upper bends and a 3.50 mm driven section. It samples
61 stations over the same span. To isolate angular resolution we held
all tube dimensions, drive, axial mesh, sampling and quadrature fixed.
Orders [0 and 1](tube.csv) are new. Orders [2 and 3](../../../experiments/lab/bench/predictions.csv)
are the `angular` and `nominal` trials made before reading the curves.

| Highest angular harmonic | RMS error | Peak error |
|---:|---:|---:|
| 0, uniform | 0.11680 | 0.1560 |
| 1 | 0.09021 | 0.1208 |
| 2 | 0.08901 | 0.1192 |
| 3 | 0.08896 | 0.1191 |

![Simulated current on the tubes and measured reflection errors for orders 0 and 3.](../../../docs/figures/feeder-current.svg)

The [cross-section](ring.csv) uses the 1.5 rad case halfway down the
line under a 1 V drive. The thickness of the band encodes the magnitude
of longitudinal surface current density. Its angular mean before taking
magnitudes reproduces the net current divided by the circumference.
The facing sides carry 0.506 A/m against 0.179 A/m on the outside.
The current distribution is a prediction. Only the reflection comparison
uses measurements.

### Could reading the plotted curves differently reverse the ranking?

Compare predictions $a,b$ to the **same** measured reflection $g$.
If the reading changes by $\delta$, the change in
$|a-g|^2-|b-g|^2$ is bounded by $2|a-b||\delta|$. The quadratic
terms cancel. [Propagate the plot-reading allowance](../../../experiments/lab/bench/trace.py)
from the two components of admittance to a disk in reflection, then
sum this bound over all five lengths. The sum of squared errors and
RMS have the same ordering here.

| Comparison | Reduction in sum of squares | Largest change allowed by reading bound |
|---|---:|---:|
| NEC2DX to Antsolve wires, 36 intervals | 0.04613 | 0.02663 |
| Antsolve wires to rounded tubes | 0.02298 | 0.01634 |
| Same tubes, angular order 0 to 3 | 0.02863 | 0.01742 |

All three differences survive this test. The bound covers reading the
graph only. A shift of one tube radius in the reference plane alone
moved the predicted reflection by up to 0.0992. Four of five order-3
predictions missed the [0.05 target](../../../experiments/lab/bench/protocol.md)
at the central readings. This apparatus does not establish common-mode
accuracy on an unbalanced installation.

## Two dipoles on the NBS range

[Table 1 of NBS TN 1089](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote1089.pdf#page=14)
has 57 measured losses. The [range study](../nbs/README.md) selected
all 36 with dimensions for straight, constant-radius dipoles. At 97,
143, 210, 311, 459 and 1000 MHz use both polarizations and separations
of 3, 10 and 30 m over a perfect plane. The transmitter is at 2 m.
Find the minimum loss independently on each receiver scan, in 1 cm steps
from 1 to 4 m, or 2 to 6 m for 30 m separation. Each run uses 12,036
positions to make **36** comparisons. The measured minima are the
observations. The receiver heights giving those minima are unpublished.

In Fortran put 100 Ω in series with a 1 V source and 100 Ω across the
receiver. The available power is $1/(8R)$ and the received power is
$R|I_r|^2/2$. The loss is $-20\log_{10}(2R|I_r|)$ in dB.
[At each native optimum](transfer.csv) we separately formed the two
port admittance matrix with the NEC2 compatibility solver and converted
it to transmission. The largest difference was 0.00022 dB. Antsolve uses
the same matrix conversion at every height.

All variants request 17 intervals per dipole. `Original` means a 10 mm
center and eight equal intervals on each arm. `Graded` keeps the drive
and uses a geometric progression on each arm. At 97 MHz the original
first arm interval is 8.9 times the drive width. `Equal` gives every
interval the same length, **including the drive**. EK selects the
extended thin-wire kernel in NEC2DX.

| Mesh and method | Mean absolute | Maximum | Horizontal mean absolute | Vertical mean absolute | Within ±1.47 dB |
|---|---:|---:|---:|---:|---:|
| Original [NEC2DX](site.csv) | 1.122 | 3.569 | 1.057 | 1.188 | 28/36 |
| Original [EK](ek-original.csv) | 1.005 | 3.132 | 0.917 | 1.093 | 29/36 |
| Original [Antsolve](../nbs/scan.csv) | 0.504 | 1.802 | 0.258 | 0.749 | 34/36 |
| Graded [NEC2DX](dx-graded.csv) | 0.558 | 1.902 | 0.328 | 0.788 | 34/36 |
| Graded [EK](ek-graded.csv) | 0.537 | 1.886 | 0.297 | 0.776 | 34/36 |
| Graded [Antsolve](default-graded.csv) | 0.504 | 1.800 | 0.258 | 0.750 | 34/36 |
| Equal [NEC2DX](dx-equal.csv) | 0.520 | 1.813 | 0.282 | 0.759 | 34/36 |
| Equal [Antsolve](default-equal.csv) | 0.504 | 1.820 | 0.259 | 0.748 | 34/36 |

All differences are in dB. Grading at a fixed drive moved a prediction
by at most **2.7144 dB** in NEC2DX, **2.2686 dB** with EK and
**0.0047 dB** in Antsolve. With conventional equal cuts the methods
give almost the same average error. The [±1.47 dB budget](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote1089.pdf#page=12)
is the authors' worst-case sum of measurement allowances. It supplies
neither a confidence interval nor a solver tolerance.

## Impedance over a lossy half-space

Both methods use Sommerfeld ground. The [7.2 MHz vertical](../radials/README.md)
has four 33 foot radials. [Severns](https://www.antennasbyn6lf.com/ARRL_articles/QEX%20Mar-Apr%202009%20Ground%20systems%20part-3.pdf#page=2)
raised them together with the hub. Use the three above-ground cases,
borrowed soil εᵣ = 30 and σ = 0.015 S/m, bare wires, and a 100 mm drive.
For the [liquid experiment](../liquid/README.md) use all six antenna and
liquid combinations in the [calibration certificates](https://dlcdnet.asus.com/pub/ASUS/EeePAD/ME581C/Cer_CE_K015.pdf#page=51).
Keep the 2 mm drive. Both reconstructions omit the tank wall.
The original meshes use equal arm intervals. Grade from each feed as
on the range, keeping the 17 vertical and 16 radial cuts per wire,
or 25 total on each dipole. Equal cuts change the feed width.

| Mean complex impedance distance | NEC2DX | EK | Antsolve |
|---|---:|---:|---:|
| Vertical, original | 10.18 Ω | 10.08 Ω | 2.23 Ω |
| Vertical, graded | 3.68 Ω | 3.66 Ω | 2.23 Ω |
| Vertical, equal | 1.82 Ω | 1.81 Ω | 2.32 Ω |
| Liquids, original | 20.97 Ω | 21.08 Ω | 13.68 Ω |
| Liquids, graded | 12.01 Ω | 13.91 Ω | 13.75 Ω |
| Liquids, equal | 9.64 Ω | 12.14 Ω | 13.32 Ω |

[Native vertical](radials.csv) and [liquid](liquid.csv) predictions use
the [same baseline](../radials/results.csv) as [Antsolve](../liquid/uncovered.csv),
taking `nominal` and `refine=1` respectively. The [controls](medium.csv)
include every method and mesh variant above. Changing only the cut
distribution moved the vertical results by up to 7.14 Ω in NEC2DX and
0.020 Ω in Antsolve. For the liquids it was 16.53 and 0.134 Ω. A stable
model can still be wrong about the feed or the material.

From 6 to 48 inches the measured change was −8.20 − j16.10 Ω. The
graded models gave −5.60 − j17.00 Ω and −5.74 − j19.83 Ω. On replacing
one liquid by the other, the errors in the change were 1.60, 0.62
and 1.21 Ω for graded NEC2DX and 1.59, 0.85 and 1.66 Ω for graded
Antsolve at 835, 900 and 2450 MHz. The [independent layer study](../liquid/README.md)
puts the omitted wall's effect on absolute impedance as high as 8.32 Ω
and its effect on these changes below 0.52 Ω.

## Gain and pattern

* [Six NBS Yagis](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote688.pdf#page=17).
  Compare with the matched folded dipole at 400 MHz. Use the
  [unrounded relative gains](../../../compatibility/validation/evidence/nbs.csv)
  from each solver. Our [native rerun](yagi.csv) agrees with the
  compatibility relative gains within 0.004 dB despite separate rounding
  of the antenna and reference to 0.01 dB. The average absolute differences
  were 0.27 and 0.29 dB. On the [same 1° rear cuts](../yagi/sector.md)
  the mean absolute errors in rejection were 2.37 and 1.67 dB in the E
  plane, 2.04 and 2.02 dB in H. Reading precision is about 0.5 dB.
  Straight back, the measured ratios were 8 and 15 dB for three and five
  elements, compared with 14.47 and 12.84 in NEC2DX and 14.94 and 14.17
  in Antsolve. Matching hardware, the physical boom and ground were omitted.
* [Hertel's dipole](https://www.hertel.us/publications/thesis.pdf#page=191).
  Use the [two feed pins and 8 mm drive](../dipole/README.md) and all
  66 measured frequencies. Split the volt between two adjacent cuts,
  then average both currents. The two rising reactance zeros, interpolated
  on the same 50 MHz grid, are near 948 and 2949 MHz measured,
  929 and 2869 MHz in [NEC2DX](hertel.csv), and 930 and 2869 MHz in
  [Antsolve](../dipole/predicted.csv). Mean absolute complex impedance errors
  were 71.8 and 63.4 Ω, with nearly identical medians of 52.2 and 52.3 Ω.
  The larger impedance peaks influence the means. Broadside gain errors
  averaged 0.085 and 0.057 in the original linear units.

## Where NEC-2 has no direct material model

The [Ohio State loop](../loop/README.md) uses a flat conducting strip,
an image plane and a finite dielectric. The [eight-inch dipole](../../../experiments/lab/eight/README.md)
uses a cylindrical conductor and jacket. Both use Antsolve's Python
formulations. Neither experiment has a directly comparable NEC-2 entry.
Replacing plastic with air or selecting a fictitious wire radius would
test a different physical problem. The [combined installation](../../../docs/insulated-doublet.md)
has numerical controls but no corresponding hardware measurements.

## Reproduce the comparison

Run from the repository root. The first command checks the saved rows
and the figures alongside the underlying experimental studies using
only the standard library.

```sh
python3 -S -m research.validation.check
python3 -S -m research.validation.paired.report
python3 -S -m research.validation.paired.dataset
python3 -S -m research.validation.paired.figures
```

For fresh predictions install the project dependencies and follow the
[Fortran build instructions](../../../compatibility/fortran/README.md#reproduce-the-experiment).
These scripts check the hashes of `nec2dx` and `somnec2d` against the
[recorded native build](../../../compatibility/fortran/build.json).
Use the matching compiler and build profile. The box script calls NEC2DX
only on the generated 605-patch geometry, outside the wire-only runner.
The older NEC2D port has [patch-specific problems](../../../compatibility/fortran/README.md#surface-patch-warning).

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
ref=.build/reference
out=$(mktemp -d)
p=research.validation.paired
for case in yagi hertel radials liquid
do
  python3 -m "$p.wires" "$ref" "$case" > "$out/$case.csv"
done
python3 -m "$p.box" "$ref" > "$out/box-native.csv"
python3 -m "$p.feeder" "$ref" > "$out/feeder.csv"
python3 -m "$p.ring" > "$out/ring.csv"
for n in 0 1
do
  python3 -m "$p.tube" "$n" > "$out/tube-$n.csv"
done
for mesh in original graded equal
do
  python3 -m "$p.range" --build "$ref" --mesh "$mesh" > "$out/dx-$mesh.csv"
  python3 -m "$p.medium" --build "$ref" --mesh "$mesh" > "$out/medium-$mesh-native.csv"
done
for mesh in original graded
do
  python3 -m "$p.range" --build "$ref" --mesh "$mesh" --ek > "$out/ek-$mesh.csv"
done
for mesh in graded equal
do
  python3 -m "$p.range" --default --jobs 4 --mesh "$mesh" > "$out/default-$mesh.csv"
  python3 -m "$p.medium" --default --mesh "$mesh" > "$out/medium-$mesh-default.csv"
done
python3 -m "$p.verify_site" > "$out/transfer.csv"
```

`dx-original.csv` corresponds to [site.csv](site.csv). The transfer
control reads the saved `site.csv`. Compare output from the medium
and tube commands by key against the combined tables. To regenerate
the original Antsolve predictions follow the individual studies linked
above. `--smoke` selects a small check in `wires`, `feeder` and `box`.
For `range` it samples one height per selected case. It cannot replace
a full scan. Append `--write` to the `dataset` or `figures` command
above to regenerate the joined data or both sizes of each figure.
