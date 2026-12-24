# What has been validated?

For measured antennas, start with the [comparison of the three solvers](accuracy.md)
or the [full experiment tables (PDF)](Antsolve-antenna-accuracy.pdf).
This page explains the numerical checks behind those results.
A historical calculation, a second numerical method and a real antenna
give us three different comparisons. The distinction matters most when
the methods agree with each other and both miss a measurement.

## Can a solver choose where a dielectric should go?

In the [block placement experiment](dielectrics.md), Antsolve chose a
position to add 4.50 Ω of reactance. A separate volume calculation at
that position gave 4.478 Ω. The [comparison](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/joint/README.md)
also checked two lossy placements, their complex radiation fields,
position and material derivatives, and heat. The calculation shares
the idealized voltage source with its reference. Its scope is small,
separated objects in air. These cases are outside the deck coverage counts.

With two lossy blocks present, the [first comparison](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/assembly/README.md#two-blocks)
also checks how each block affects the other. The predicted interaction
was 0.02619 − j0.09048 Ω. Volume integration gave 0.02625 − j0.09031 Ω.
The test separates repeated scattering through the metal from direct
scattering between the blocks.

For the [offset placement](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/assembly/README.md#offset-block-and-circular-dipole)
we replaced the faceted dipole with a circular one. The first mesh
missed both slopes for moving B by itself. Refining both cubes before
exchanging results brought the largest discrepancy down from 3.76% to
1.83%. All 12 required comparisons passed, including the power lost in
each block. Reversing the material list along with the objects changed
those powers by less than one part in a trillion.

When two slabs share a face, [the interface test](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/split/README.md)
starts with both permittivities set to one. Integrating the bare dipole's
field in the two volumes predicts the change in admittance and heating
as each material departs from air. On the third mesh, differentiating the
coupled solution agreed within 0.27% for admittance and 0.19% for heat.
For the measured loop with **touching PTFE and HiK**, the resonance
decrease was 6.66% in the lab and 6.39% in Antsolve.

At full contrast, we [illuminated a split cube](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/split/volume.md)
with the electric field first perpendicular to the interface and then
parallel. The two methods agreed within 0.25% on the complex far field
and 1% on absorption at the finest resolutions. Turning off both losses
exposed apparent absorption of nearly 3% of the incident work on the
coarsest grid. Refining the surfaces reduced it below 0.06%. A separate
integral of the fields radiated by the interior equivalent currents
accounted for the deficit.

## Can a round-wire model resolve a small gap?

For two 2 mm diameter wires 0.2 mm apart at their surfaces, the earlier
[faceted calculation](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/joint/wire_modes/README.md) missed
the opposite-drive spacing derivative by 29.08%. With circular cross
sections [the discrepancy](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/assembly/README.md#close-wires)
fell to 0.182%. A second spacing and a complex drive mixture were reserved
for comparison after the predictions had been recorded. These tests use
open conducting tubes. The ordinary deck and line-current models still
have their own close-spacing limits.

## Does a gradient predict the right clearance?

A 12 m floating tube runs parallel to one leg of a ladder line.
The first sweep down to 50 mm never reached a 5% change in feed
impedance. In a [second sweep at smaller gaps](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/assembly/README.md#below-50-mm)
the lowest angular order missed the crossing. With higher orders
on the support, Antsolve used its translation derivative to propose
**4.44 mm**. At that fixed gap the refined calculation predicted
5.0015% and a [separate support model](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/assembly/wirecheck/few.md)
gave 5.0008%. The two calculations share the driven antenna basis
and idealized feed. They integrate coupling to the support independently.
The comparison uses perfect metal in free space. The
[copper calculation](assemblies.md#a-ladder-line-beside-a-support)
tests heating separately.

## Can both solvers do the job?

Yes on the [87 reference programs](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/coverage.md) in the capability audit. Each method completed all 171 scheduled actions on the original wire intervals. The programs cover the [35 supported card names](cards.md), including all 33 from the fixed-column grammar plus `GH` and `PL` for free fields. Passing requires all the requested results, including fields, output files and restarts. A test of one card option does not establish every combination of options.

The [113-case replay](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/README.md#replay-on-existing-inputs) checks execution order and reuse. Each of the 274 Antsolve actions agrees with a fresh calculation. Running NEC-2 through the same wire adapter, with the historical executor bypassed, reproduces its untimed listings and files. Some programs occur in both sets.

Both methods accepted 86 of the 87 programs when asked to split each wire interval in two. In the remaining program, two unconnected dipoles cross in the middle of their central intervals. Bisection would put endpoints at the crossing and create a joint. Both solvers rejected that mesh and completed the job with thirds. A change to the number of pieces can change what the numerical model treats as connected.

The [wire integration audit](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/integration/paths.md) first isolates the reduced line potential. It compares 17 feed impedances and 27 geometry derivatives with independent integrals and checks junction charges and ground corrections. For the full Antsolve calculation the [physical checks](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/default/README.md) also test the effects of a circular cross section, open ends and local refinement.

### How did Antsolve handle existing antenna models?

Antsolve [completed 190 of 192 public decks](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/default/README.md#public-models), returning 4,984,652 field samples. Two decks had wires occupying the same span twice. Antsolve identified the conflicting wires. We kept those inputs unchanged and counted the rejections.

On 149 completed models in free space or over a perfect plane we also integrated the first far-field pattern and compared it with source power after losses. Ten differed by more than 1%. Nine used surfaces that failed a closure test. One specified its intended frequency after the last calculation. All ten issued a warning. These checks measure execution and energy balance. For comparisons with measurements and independent solutions see [physical validation](galerkin.md).

## Does it reproduce NEC-2?

Use `--compat` or `NEC2()` with the original cut locations for historical reproduction. The [reference builds](qualification.md) are the reconstructed January 1981 listing for fixed columns and NEC2DX for free fields. A program passes only when every applicable input profile passes. The checks cover behavior, physical quantities within prespecified limits, report structure and required external files. Both profiles run all ten manual examples.

| Development set | Programs passing | What it exercises |
| --- | ---: | --- |
| Smoke | 12 / 12 | Basic input, output and sweeps |
| Inventory | 138 / 150 | All 288 comparisons with usable reference data. Twelve guarded comparisons remain unverified. |
| Generated variants | 192 / 192 | Controlled changes to wire calculations |
| First public set | 104 / 105 | 186 program and profile pairs |
| Second public set | 80 / 82 | 142 pairs from other projects |
| Spot checks | 5 / 5 | Ten pairs on a small separate sample |

These are the [frozen development expectations](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/check.md), measured again whenever the backend changes. Keep the sets separate. The two larger public sets influenced development after their first assessments. Their independent first results were 41/105 and 66/82 on older builds. **The independent 99% target remains open.** No personal models contribute to the public scores.

## A complete report comparison

For the [14-element Yagi](yagi.md), we ran the same [DK7ZB reconstruction](../examples/yagi-dk7zb.nec) and [rounded redesign](../examples/yagi-default.nec) through Antsolve in compatibility mode and native Fortran NEC2DX. Each requested 41 frequencies in 250 kHz steps from 430 to 440 MHz, with a horizontal cut from 0° through 360° at 1° intervals. The last row repeats the forward direction.

**All 29,602 radiation pattern rows and all 82 feedpoint rows matched byte for byte in compatibility mode.** Each listing had 31,153 lines, including three lines of attribution echoed from the deck. Outside the banner and timings, the only differences were the signs of zero-valued segment coordinates in the current table. There were 369 such rows on the original geometry and 123 on the redesign.

NEC2DX put the improvement in minimum front-to-rear ratio at 18.93 to 25.79 dB. Both minima occurred at 440 MHz. Antsolve predicted 19.73 to 28.96 dB, with the new minimum at 430 MHz. The [design notes](yagi.md#what-changed-across-the-band) give the result across the band. The [earlier design](../examples/yagi-redesign.nec) optimized with NEC-2 gave a minimum of 29.12 dB in that solver and 246 signed-zero differences in its current table.

On the [design optimized with construction errors](tolerances.md), all 14,801 pattern rows and 41 feed rows also matched. The current table had 328 signed-zero differences and two phase differences of 0.001° at 431 MHz. The [paired builds](../examples/data/yagi_builds.csv) use the Fortran listing directly.

For the [extra gain margin](../examples/yagi-margin.nec) follow-up, all 41 feed rows and 14,800 of 14,801 pattern rows matched. At 436.25 MHz and 259° the θ field magnitude differed by one unit in the last printed place. All printed gains agreed. The current table had 328 signed-zero differences. In the full checkout, `tests/readme_reference.py` records the differing numerical fields.

### A smaller Yagi

We gave the [original](../examples/yagi-original.nec) and [trimmed](../examples/yagi-trimmed.nec) Yagi files to the native Fortran NEC2DX executable and Antsolve. Each listing has 6,615 lines. We set aside the program banner, 31 matrix timings and the final run time. That leaves 6,582 lines per design, including 2,263 pattern rows.

* For the **trimmed Yagi**, all 6,582 lines matched byte for byte, including line endings.
* For the **original Yagi**, 6,551 lines matched. At all 31 frequencies, one segment coordinate in the current table printed as `-0.0000` in NEC2DX and `0.0000` in Antsolve.

We used NEC2DX’s printed impedance and forward power gain to [calculate SWR and realized gain](../examples/README.md#read-the-plot) at all 31 frequencies. The trimmed Yagi’s worst SWR was 1.85:1 and its lowest forward realized gain was 7.09 dBi. Using the unrounded Antsolve results gives 1.85:1 and 7.08 dBi. The last digit changes because NEC2DX prints power gain to two decimal places. These are predictions for the same free-space model. See the [measurement comparison](#how-close-is-the-prediction-to-a-real-antenna) for other Yagis tested on a range.

### A quarter-wave vertical

The [vertical](../examples/vertical.nec) in the [worked examples](worked-examples.md) is a smaller direct check. We ran the free-field file through the native NEC2DX executable and through `antsolve --compat`, both from new directories. Both wrote 603 lines. The program banner, three matrix timing records and the final run time are the only differences. The other 598 lines agree exactly on this build, including the feedpoint data and all 273 pattern rows. This example is separate from the public scores. Other models can pass with small differences in printed values.

The [release verification](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/evidence/rc2/README.md) records the build, the comparison and the commands to repeat it in the research checkout.

## What still differs?

Three programs in the public sets remain outside the acceptance limits.

* **Moxon with zero-length transmission line.** The historical reference emits a floating-point diagnostic and nonfinite data. Antsolve rejects the singular job.
* **Coastal soil.** Both historical ground generators reported underflow. The capture failed before the comparison. A [separate check](coastal-reference.md) reproduced the printed results but leaves the original failed measurement in place.
* **Network terminal with almost zero current.** Two currents near 10⁻¹⁵ A differ by about 2.9 × 10⁻¹⁹ A. Dividing by that current amplifies the difference beyond the [terminal impedance tolerance](qualification.md#two-remaining-failures). Both main feed impedances agree to printed precision.

The [backend scope](backend.md#current-scope) describes other input and execution limits. The historical saved file format requires NEC-2 on the original intervals. Use a matching solver to read its saved systems.

## How close is the prediction to a real antenna?

The [original comparison CSV](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/expanded/comparisons.csv)
puts published measurements beside original Fortran NEC2DX, OpenNEC
2.5.1 and Antsolve predictions. It also includes NEC-2's extended kernel
and selected calculations from the literature. The [study notes and
replay commands](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/expanded/README.md) identify
which physical inputs each run accepts, which parts were omitted and
which comparisons depend on a reconstruction choice. The [dipole
and sphere](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/expanded/sphere.md) test how a
nearby dielectric changes the beam. The [cube data](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/expanded/cube.csv)
test the dielectric calculation separately. The [second comparison](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/reconstruction/README.md)
keeps the observations fixed and changes the construction of two loops,
the rod and box junctions and the wall over the liquid. It retains the
original scores in the same table.

The [two reports](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/publication/README.md) give
the apparatus, model choices and measurements for each experiment.
For the [parallel rods](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/ladder/measurement.md),
the replay reconstructs two complex currents at each height before
taking their sum and difference. A [pickup calculation](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/ladder/pickup.md)
estimates the effect of the instrument's unknown bearing. It uses
the same solved fields in each orientation and leaves the measured
comparison unchanged.
The [upper resonance scan](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/coaxial/height.md)
and [resistance bounds](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/coaxial/peak.md) test
how far the feed and its reference plane can explain the differences
on vertical cylinders. The [ground contact study](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/contact/README.md)
keeps the prototype for insulated radials on soil separate from the
three elevated bare-wire controls.

The original comparison uses gradual changes of segment length around the feed on
the range and liquid dipoles and the vertical. The earlier studies below use one short feed
and equal cuts along each arm. We also checked uniform cuts including
the feed and NEC-2's extended thin-wire kernel. For the [box](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/paired/README.md#monopole-on-a-box)
the original comparison uses 11 cells across the top and eight wire intervals.
The finer comparison [below](#beyond-nec-2) uses 21 and 16.

On the [NBS dipole range](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/nbs/README.md), Antsolve's
mean absolute error in minimum path loss was **0.26 dB horizontal and
0.75 dB vertical** across 36 measurements. Both discrepancies larger than
the facility's ±1.47 dB worst-case budget occurred with vertical dipoles
30 m apart. The [measurement studies in the full checkout](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/README.md)
also compare a [dipole's gain with its impedance](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/dipole/README.md),
check a [vertical over real soil](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/radials/README.md)
and test the loading of a [loop by a solid dielectric](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/loop/README.md).
[Paired measurements](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/liquid/README.md) show
how the impedance changes when the liquid beside a dipole is replaced.
All three original runs treat the liquid as a homogeneous half-space.
An independent calculation puts the effect of the omitted 2 mm wall
at 6.89–8.32 Ω. The [layered calculation](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/wall/README.md)
adds the wall without moving the liquid or changing the round tubes.
It reduces the mean absolute error over the six impedances from
13.71 to 8.20 Ω. The corresponding error in the three liquid changes
falls from 1.39 to 1.11 Ω. The wall's permittivity is assumed.

We ran each method on six existing Yagi reconstructions from [NBS Technical Note 688](https://doi.org/10.6028/NBS.TN.688). The measured and simulated gains are relative to a matched folded dipole at 400 MHz. Each simulation uses the same method for the array and its reference. The nominal decks assume free space and omit the boom, supporting structures and matching hardware. Some driver dimensions are reconstruction choices.

| Measurement | Range | NEC-2 | OpenNEC | Antsolve |
| --- | ---: | ---: | ---: | ---: |
| Three elements, forward gain relative to the reference | 7.10 dB | 6.77 dB | 6.77 dB | 6.70 dB |
| Three elements, H-plane half-power beamwidth | 72° | 88.1° | 88.0° | 89.1° |
| Three elements, front to back | 8 dB | 14.47 dB | 14.47 dB | 14.94 dB |
| Five elements, forward gain relative to the reference | 9.20 dB | 8.97 dB | 8.97 dB | 8.93 dB |
| Five elements, H-plane half-power beamwidth | 56° | 57.2° | 57.2° | 58.2° |
| Five elements, front to back | 15 dB | 12.84 dB | 12.84 dB | 14.17 dB |

Going from three elements to five increased the measured front-to-back
ratio by 7 dB. All three predicted a decrease. The
[driver and mesh checks](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/yagi/README.md) with
Antsolve gave decreases between 0.74 and 1.01 dB in all five versions.
This ratio uses the direction directly behind the antenna. For the
[14-element design](yagi.md) we ask about the strongest lobe over
the entire rear half of a horizontal cut.

We also checked that [rear sector on all six arrays](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/yagi/sector.md).
For the plane perpendicular to the elements, Antsolve overestimated
rejection on the three-element Yagi by about 7 dB and underestimated it
on the five-element one by about 2 dB. On the four longer arrays
the largest difference was about 1.4 dB. We read the printed curves
to roughly 0.5 dB. The uncertainty of the measurements themselves is
unknown. These comparisons all come from the same NBS report.

On [all six arrays](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/validation/nbs.md), the three methods predict too little forward gain. Mean absolute differences are **0.266 dB for NEC-2**, **0.265 dB for OpenNEC** and **0.293 dB for Antsolve**. The differences between methods are below the 0.2 dB repeatability estimated for gain on the range. The larger beamwidth and front-to-back discrepancies are good reasons to check the quantity you plan to use.

### How we read the sphere pattern

[Figure 3 of Rolly et al.](https://www.nature.com/articles/srep03063.pdf#page=4)
describes the radius in terms of field magnitude. We checked it against
the [dB scale in figure 2](https://arxiv.org/pdf/1309.6286#page=5).
Treating a radius of 0.1 as −10 dB (power) instead of −20 dB (field)
reduced the mean disagreement across 38 shared directions from
3.30 to 0.41 dB. An independent calculation with the paper's ideal
point dipole also reproduced the plotted theoretical curve much more
closely on the power scale. The [comparison notes](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/expanded/sphere.md)
include both readings. We use figure 2 directly for the pattern errors,
with a floor at −15 dB.

### Where does the choice of model matter?

On the NBS range, replace the eight graded intervals on each arm
with eight equal intervals while keeping the short 10 mm feed fixed.
Mean loss error rises from **0.56 to 1.12 dB** for NEC-2. Antsolve
stays at **0.50 dB**. The largest change in one prediction is
2.71 dB versus under 0.005 dB. Changing the feed width as well as
the mesh can reverse a comparison. On the vertical, widening the
driven section from 10 to 60 cm to make the vertical segments equal
gave 1.82 Ω error for NEC-2 and 2.32 Ω for Antsolve. The [original
controls](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/paired/README.md) document both tests.

On a 60 mm monopole mounted on a 100 mm metal box, current spreads
across the top. At 1140 MHz with the wire in the center the measured
admittance was about 44.5 + j0 mS. NEC-2 and OpenNEC both gave about
20.5 + j23.1 mS. The original Antsolve wire and patch model in the
figure gave 45.3 + j11.4 mS. The two published NEC-5
models gave about 39.2 + j20.4 and 41.5 + j17.0 mS. The measured trace
and the NEC-5 traces come from the same replot. The
[mesh comparison](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/expanded/metal.md#wire-on-a-box)
explains which differences we can attribute to the solver.

<picture>
  <source media="(max-width: 720px)" srcset="figures/monopole-box-narrow.svg">
  <img src="figures/monopole-box.svg" alt="Center mounting. Antsolve follows the conductance peak more closely. Both calculations put the susceptance zero above the measured crossing. OpenNEC overlaps NEC-2 at this scale.">
</picture>

The [bonded surface calculation](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/bond/README.md)
at 1140 MHz gives 40.28 + j13.28 mS on the 780 mm sheet and
42.04 + j12.97 mS over an infinite plane. That change of return
surface accounts for little of the susceptance discrepancy. On
[twelve rods over a square sheet](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/square/README.md)
with no box, including the finite screen reduced the mean resistance
error from 13.46 to 2.10 Ω at the measured resonance frequencies.

We also tested [resonance from the dimensions](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/resonance/README.md).
For the forward prediction we sized the mesh as though each rod were
0.225 wavelengths high. No measured frequency enters the sweep.
Two meshes, three solvers and twelve rods gave 72 crossings in 566
direct calculations. At each proposed resonance the solver had to give
at most 0.005 Ω absolute reactance in Mann’s doubled convention, with
a change of sign within 0.02% of the frequency. We scored every finer
mesh against the [measurements](accuracy.md#resonance-from-dimensions).
The [additional feed controls](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/feedstudy/york.md)
keep the tip fixed and change the transition at the screen.

On the two-wire feeder, both the tube shape and the allowed current
distribution change relative to the original wire model. The [controlled
comparison](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/paired/README.md#two-wire-feed)
below changes only the angular orders on identical tubes. It shows
simulated current halfway down the line, followed by errors against
the measured reflection at five lengths.

<picture>
  <source media="(max-width: 720px)" srcset="figures/feeder-current-narrow.svg">
  <img src="figures/feeder-current.svg" alt="On the 86 mm half-length antenna, simulated axial current density is 2.8 times as high on the facing surfaces. Allowing it to vary reduces reflection error at four of the five lengths.">
</picture>

### Can a bent, insulated line share a calculation with a wall and soil?

The [insulated doublet](insulated-doublet.md) has several distinct checks.
On [straight wires](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/sleeve/axial/README.md), a Maxwell
solution through the plastic checks the thin-jacket approximation.
The largest difference in complex impedance change across three lossy
dipoles was 0.0021% or less. A [uniform cross section](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/sleeve/line/README.md)
checks the line impedance and propagation speed inferred from standing
waves on two finite lengths. A [volume calculation](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/sleeve/volume/README.md)
checks the wall's effect on the complete antenna, including its small
common-mode current. The volume and surface calculations share the wire
and jacket model. The [physical comparison](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/sleeve/bench/README.md)
still needs measured data.

### How much common current does the wall induce?

We placed a dielectric wall beside the insulated feeder and calculated
both upward wire currents at 25 heights. At each height we took the
half-sum and subtracted the corresponding result without the wall.
Keeping complex phase matters. On unequal arms at 8 m the current
changes from −21.70 + j411.22 to −20.60 + j407.23 µA per volt.
The change is about 4.15 µA/V.

The [independent calculation](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/ladder/installation-method.md)
uses straight line currents, a static correction for insulation,
a volume mesh inside the wall and its own ground integration. Antsolve
models the tube surfaces and the faces of the wall. For arms of 10 m
each the two complex profiles differ by **0.12%**. For 9 m and 11 m
arms the difference is **0.06%**. Both percentages use the norm of
the difference divided by the norm of the second profile.

<picture>
  <source media="(max-width: 720px)" srcset="figures/wall-current-narrow.svg">
  <img src="figures/wall-current.svg" alt="At 7.1 MHz the two predictions for the unequal arms almost coincide. Adding wire panels near the wall reduces the largest local disagreement from 4.75% to 0.43%.">
</picture>

*A separate [local check](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/ladder/installation.md#single-heights-near-the-panel)
keeps each wall mesh fixed and splits only the nearby straight wire
panels. It starts with the guide tube mesh. Shading marks the part
of the sampled height range beside the wall, which ends at 3.7 m.
The first plot shows magnitudes at a 1 V peak drive. The second
compares the complex changes at each height. The wall and feeder
have only numerical validation together.*

### What the feed measurements tell us

* In the [eight-inch coated dipole](coated-dipole.md), two independent
  calculations agree near 623.5 MHz. An early printing of the measured
  points puts the first resonance around 633 MHz. Eleven of 40 readings
  fall outside the combined graph and numerical allowances. The largest
  discrepancies near the upper side of resonance survive mesh refinement.
* For a [dipole fed by a two-wire line](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/lab/bench/README.md),
  we fixed the rounded tube geometry and original surface predictions
  before reading the 1962 graphs. The [subsequent comparison](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/paired/README.md#two-wire-feed)
  added both wire models and varied current around the same tubes.
  Four of five complex reflection differences exceeded 0.05 at the
  marker centres. The largest was 0.119. [Reading voltage across the
  line](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/transitions/README.md#voltage-and-current-at-the-same-plane)
  changed the estimated reflection by up to 0.028.
* A [wider pair with an image plane](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/transitions/image-line.md)
  missed the same target on six of seven reserved rows. The errors
  were mostly in phase. The predicted ratio of arm to feeder current
  peaks fell clearly below the reading range at $kh=\pi$ and 4 rad.
* In [Cambridge's measured transmission data](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/modes/README.md#how-well-balanced-is-the-source),
  shifting one input by +2° or −2° gives very different amounts of
  common mode. A [model with tapered launches](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/transitions/README.md#conversion-at-the-cambridge-receivers)
  missed the common power fraction by 10.3 dB on average for three
  wires at 11 frequencies. The analyzer measured each path separately.
  [Reconnecting the second cable](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/reconstruction/launch.md#does-the-same-port-reflect-the-same-wave)
  also changed the reflection at a fixed port. The measured common
  fraction combines those separate readings.
  [Currents along a feeder](feeder-site.md#read-the-currents-on-both-wires)
  need their own comparison.
* On a [bare monopole over four disks](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/lab/screen/bare.md),
  the [coaxial feed model](coaxial-feed.md) predicted the measured
  ordering of resistance and reactance across all four disk sizes.
  The mean complex impedance error was 1.59 Ω at 599.6 MHz under the
  [original reference-plane convention](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/coaxial/README.md#four-measured-disks).
  The ordering agrees for both possible signs of the analyzer correction.
* For [14 other rod and disk combinations](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/monopole/results.md)
  we recorded all three programs’ predictions before reading the
  measurement files. Antsolve's mean absolute error in reflection
  magnitude was 0.0114. NEC-2 and OpenNEC each averaged 0.0334 with
  finite wire grids that failed the power check. The same laboratory
  supplied all 18 configurations.

These comparisons keep numerical variation separate from reading
uncertainty and differences in the actual antenna. The disk experiment
uses a separate dataset from the insulated dipole.

### The feed on the metal box

[Sixteen complex admittances](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/feedstudy/README.md)
let us vary the description of the connector without changing the
measurement. The standard Antsolve calculation uses a 7.5 mm voltage
band. A separate research model follows the pin through the roof of
the box into a short air line. We recover voltage and current at the
roof. The line calculation also uses a capped tip and a finer rod mesh.
The result depends on which quantity we compare.

| Mean error over eight frequencies | Antsolve band | Antsolve coax |
|---|---:|---:|
| Center, admittance | 8.16 mS | **7.10 mS** |
| Offset, admittance | **1.53 mS** | 1.72 mS |
| Center, impedance | 7.57 Ω | **6.02 Ω** |
| Offset, impedance | 5.27 Ω | **5.04 Ω** |

At 1140 MHz the measured impedance magnitude is about 22 Ω at the
center and 48 Ω off center. An error of a few ohms matters more at
the lower impedance. In mS the absolute error is 1000 times the
impedance error divided by the product of the two impedance magnitudes
in ohms. The center discrepancy therefore looks much larger in mS.

[Two readings of the experiment](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/feedstudy/sources.md)
differ by as much as 7 mS in center susceptance at 1100 MHz.
They also leave the position of the measurement plane unresolved.
The study keeps the original readings for every model. With an assumed
±1 mS allowance for each measured component, a matched 50 Ω delay
cannot account for ten of the sixteen discrepancies. A more general
passive connector is still possible. The explicit
air line remains a research calculation. The installed
[coaxial monopole solver](coaxial-feed.md) requires rotational symmetry.

## Beyond NEC-2

On the [routed doublet](../examples/README.md#routed-doublet), splitting each of 49 intervals in half changes impedance by 41.26 Ω with NEC-2 and 0.09 Ω with Antsolve. To tell whether a stable answer is also a good one, compare it with an independent calculation or a measurement.

The [default solver guide](galerkin.md) explains the choice of Antsolve. The [physics study](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/default/README.md) repeats 235 historical probes, compares eight single and paired cylinders with a spectral solution, and checks local power at both ends of physical feed wires.

* **Feed lines.** The local error around passive bends was below 0.5% of accepted power across the tested boxes and frequencies. Closely spaced parallel wires can still have a large impedance bias. A spacing of 1.1 diameters gave about 91% error relative to an ideal line.
* **Stepped diameters.** Transfer admittance agreed to numerical precision with the ports exchanged in all 54 tests, including the extended kernel. Lossless source work agreed with radiated power within 0.0033%.
* **Wire and surface junctions.** On the center-fed cube, the mean complex admittance error fell from 31.46 mS for NEC-2 to 6.62 mS for Antsolve. The controls with a wire attached to the box radiate 1.5–4.8% too much power.

The [research log](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/validation/log.md) draws on the [NEC-4 theory and NEC-5 validation manuals](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/validation/history.md). Antsolve keeps the original NEC-2 calculation available. It implements neither later code. The raw studies live in the research checkout.

## Can I trust an optimized design?

1. **Check the gradient** on a fixed mesh. The [Yagi example](../examples/optimize_yagi.py) varies five dimensions. The tests compare the derivative in each direction with centered changes of 10 μm.
2. **Check different cuts** on the initial and final designs. Keep the feed width and other physical dimensions fixed. The [mesh guide](meshing.md) checks a 1% target and measures the change again on an unused 43-segment mesh.
3. **Check power conservation** separately. For free space or perfect ground, [integrate the field](design.md#check-the-numerical-result-separately), add component losses and compare with accepted power. Converge the angular quadrature. A small residual is necessary but does not establish stability of impedance or local fields.
4. **Test the objective at additional frequencies and directions.** In the [five-parameter optimization](../examples/README.md#yagi-optimization), mean gain improves even as performance at the low end of the band drops.

The [wire integration study](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/integration/README.md) shows how an earlier rule predicted the wrong sign for the reactance slope on close parallel wires. The reduced line calculation now agrees with the independently integrated slope on those cuts. Antsolve also includes a local surface correction. The [release guide](release.md) lists the commands used to reproduce the checks. The research checkout keeps the [verification records](https://github.com/physicsrob/antsolve/tree/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/evidence) for each tested build.
