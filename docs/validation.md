# Numerical validation

For a comparison with real antennas, start with [measurements](accuracy.md)
or the [19 experiments in the validation report](Antsolve-antenna-accuracy.pdf).
Here we check three things that can go wrong before a prediction reaches
the workbench.

* [The equations](#beyond-nec-2) can miss a physical effect even on a fine mesh.
* [The mesh and feed model](#where-does-the-choice-of-model-matter) can move
  the answer more than a change to the antenna.
* [A deck can run](#does-it-reproduce-nec-2) yet produce different results
  from the original program.

## Beyond NEC-2

At 7.1 MHz over soil we split each segment of the [routed
doublet](../examples/README.md#routed-doublet) in two, including the
drive. Going from 49 segments to 98 changed the impedance by 41.26 Ω
in NEC-2 and 0.09 Ω in Antsolve. A stable answer can still be wrong. The checks below use a
second solution, reciprocity or energy conservation.

### Straight wires and ground

For [eight single and paired cylinder cases](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/default/protocol.md) we fixed the
cases before calculating the answers. These are the largest errors on
the middle of three meshes against an independent spectral solution.

| Quantity | NEC-2 | Default solver |
| --- | ---: | ---: |
| Complex feed impedance | 1.51% | **0.033%** |
| Two complex field samples | 1.47% | **0.0066%** |
| Radiated power | 2.89% | **0.010%** |

This tests a defined wire model. A [separate solution over ground](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/galerkin/earth_reference.md)
accounts for energy entering the soil. At three heights over a perfect
plane and the same heights with `GN 2` over soil, the default solver's
largest errors were 0.056% in impedance, 0.055% in the two complex
field samples and 0.095% in power radiated into air.

### Independent checks on the same antenna

* **Power at the bends.** On a [25-segment doublet](diagnostics.md),
  NEC-2 predicted 162% as much radiation as input power. Antsolve
  used 72 internal intervals to balance total power. The local imbalance
  around the passive bends fell from 64% to 0.38% of input power.
  The [1 mm spacing change](diagnostics.md#checking-a-change-in-a-design)
  checks whether the resistance derivative also respects that balance.
* **Reciprocity.** At a step in diameter, swapping two sources changed
  transfer admittance by up to 85% with the earlier extended kernel.
  The default solver agreed to numerical precision in all [54 cases](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/default/evidence/steps.csv).
  Radiation and source work agreed within 0.0033% on lossless wires.
* **Near fields.** With currents fixed, we integrated fields from
  infinitesimal current elements and compared the result with Antsolve's
  current and charge calculation at [5,808 exterior points](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/default/README.md#wire-fields-from-the-feed-to-the-tip).
  The relative vector error was below 10⁻¹⁰. This isolates the field
  projection. For points inside the wire see [the radius rule](numerics.md#near-fields-on-a-wire-or-its-extended-axis).
* **Receiving antennas.** In [24 tests](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/default/README.md#receiving-power)
  the power removed from a plane wave agreed with scattered power plus
  losses within 0.00081%.

### Limits of the wire and patch models

In an open two-wire line with axes two diameters apart, the line-current
model put the impedance 6% above the ideal TEM value. At 1.1 diameters it
was 91% high, even with many segments. Use [tube surfaces](assemblies.md)
when current can crowd toward the gap.

Wire attachments to a metal box radiated **1.5–4.8% too much power**
in the [attachment controls](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/default/README.md#wire-on-a-box).
A [thin open reflector](surfaces.md#which-surfaces-work) lost about 43%
of input power even after a ninefold increase in patch count. Use a
closed volume for NEC-2 patches. For low wires, check the
[choice of ground model](diagnostics.md#low-wires-over-soil).

The [physics study](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/default/README.md)
records the protocols and remaining errors. The [historical notes](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/validation/history.md)
discuss NEC-4 and NEC-5. Antsolve implements its own equations.

## Dielectric bodies and narrow gaps

In the [block placement example](dielectrics.md), Antsolve predicted
where a dielectric would add 4.50 Ω of reactance. A [volume calculation](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/joint/README.md)
there gave 4.478 Ω. Both use the same idealized voltage source.
With [two blocks](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/assembly/README.md#two-blocks) the change from their interaction
was 0.02619 − j0.09048 Ω in Antsolve and 0.02625 − j0.09031 Ω by
volume integration.

For [two slabs sharing a face](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/split/README.md), changing each
material slightly from air let us check derivatives against the
bare dipole's field integrated in each volume. The third mesh agreed
within 0.27% for admittance and 0.19% for heat. At full contrast the
[split cube](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/split/volume.md) tests used both polarizations.
The finest meshes agreed within 0.25% for complex far field and 1% for
absorption. With losses turned off, apparent absorption fell from
nearly 3% of incident work to below 0.06% as we refined the surface.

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

## How close is the prediction to a real antenna?

See [the experimental results](accuracy.md) for absolute errors. The
following checks vary one assumption at a time where possible. The
wall and ladder line have only numerical comparisons.

### Where does the choice of model matter?

On the NBS range we replaced eight graded intervals on each arm with
eight equal ones, keeping the 10 mm feed fixed. The mean path loss
error rose from 0.56 to 1.12 dB for NEC-2. Antsolve stayed at 0.50 dB.
The largest change at any one point was 2.71 dB with NEC-2 and under
0.005 dB with Antsolve. [Holding the feed width fixed](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/paired/README.md#monopole-on-a-box)
matters because varying it can reverse the comparison.

On the [two-wire feeder](https://nvlpubs.nist.gov/nistpubs/jres/66D/jresv66Dn6p775_A1b.pdf#page=3), both the tube shape and the allowed current
distribution change relative to the original wire model. The [controlled
comparison](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/paired/README.md#two-wire-feed)
below changes only the angular orders on identical tubes. It shows
simulated current halfway down the line, followed by errors against
the measured reflection at five lengths.

<picture>
  <source media="(max-width: 720px)" srcset="figures/feeder-current-narrow.svg">
  <img src="figures/feeder-current.svg" alt="On the 86 mm half-length antenna, simulated axial current density is 2.8 times as high on the facing surfaces. Allowing it to vary reduces reflection error at four of the five lengths.">
</picture>

Restricting current to be uniform around each tube gave an RMS
reflection error of 0.117. Allowing it to vary gave **0.089**. Both
wire programs gave 0.147 with the original thin-wire geometry.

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

At the center, measured admittance at 1140 MHz was about 44.5 + j0 mS.
NEC-2 and OpenNEC gave about 20.5 + j23.1 mS. The figure below uses
Antsolve's earlier **wire and patch** model (45.3 + j11.4 mS). The
[model used in the report](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/bond/README.md) bonds a tube to the box
and gives 40.28 + j13.28 mS. A substantial susceptance error remains.

<picture>
  <source media="(max-width: 720px)" srcset="figures/monopole-box-narrow.svg">
  <img src="figures/monopole-box.svg" alt="Center mounting. Antsolve follows the conductance peak more closely. Both calculations put the susceptance zero above the measured crossing. OpenNEC overlaps NEC-2 at this scale.">
</picture>

The dimensions of the actual connector are unknown. The air line
through this box is a research calculation. The installed
[coaxial monopole solver](coaxial-feed.md) requires rotational symmetry.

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

### How much common current does the wall induce?

For the [insulated doublet](insulated-doublet.md) we checked the
[thin jacket](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/sleeve/axial/README.md) against a straight-wire solution
through the plastic. Across three lossy dipoles the difference in complex
impedance change stayed within 0.0021%. A [uniform cross section](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/sleeve/line/README.md)
checks the line impedance and propagation speed separately.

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

## Does it reproduce NEC-2?

For the [scores and three remaining failures](qualification.md) use
`--compat` or `NEC2()` on the original segmentation. The default solver
can read the same program and give different physical predictions.

Both solvers completed all 171 actions in [87 programs](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/coverage.md)
spanning [35 card names](cards.md), including fields, files and restarts.
Both rejected bisection on one program. Adding cuts where two wires
cross would make an electrical joint. Dividing into thirds worked.
In a [separate replay](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/README.md#replay-on-existing-inputs), all 274
actions with reused state matched fresh calculations.

The default solver [ran 190 of 192 public models](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/default/README.md#public-models).
Two contained duplicate wires. Of 149 free-space and perfect-ground
models checked for power balance, ten missed by more than 1%. Nine
had surfaces that failed a closure test and one set the intended
frequency after the last action. All ten triggered a warning.

## A complete report comparison

For the [14-element Yagi](yagi.md), we ran the same [DK7ZB reconstruction](../examples/yagi-dk7zb.nec) and [rounded redesign](../examples/yagi-default.nec) through Antsolve in compatibility mode and native Fortran NEC2DX. Each requested 41 frequencies in 250 kHz steps from 430 to 440 MHz, with a horizontal cut from 0° through 360° at 1° intervals. The last row repeats the forward direction.

**All 29,602 radiation pattern rows and all 82 feedpoint rows matched byte for byte in compatibility mode.** Each listing had 31,153 lines, including three lines of attribution echoed from the deck. Outside the banner and timings, the only differences were the signs of zero-valued segment coordinates in the current table. There were 369 such rows on the original geometry and 123 on the redesign.

All 14,801 pattern and 41 feed rows also matched on the
[tolerance design](tolerances.md). Its current table had two 0.001°
phase differences in addition to signed zeros. For the
[extra gain margin](../examples/yagi-margin.nec) one field amplitude
differed by one unit in the last place. All printed gains agreed.

### A smaller Yagi

We gave the [original](../examples/yagi-original.nec) and [trimmed](../examples/yagi-trimmed.nec) Yagi files to the native Fortran NEC2DX executable and Antsolve. Each listing has 6,615 lines. We set aside the program banner, 31 matrix timings and the final run time. That leaves 6,582 lines per design, including 2,263 pattern rows.

* For the **trimmed Yagi**, all 6,582 lines matched byte for byte, including line endings.
* For the **original Yagi**, 6,551 lines matched. At all 31 frequencies, one segment coordinate in the current table printed as `-0.0000` in NEC2DX and `0.0000` in Antsolve.

### A quarter-wave vertical

The [vertical](../examples/vertical.nec) in the [worked examples](worked-examples.md) is a smaller direct check. We ran the free-field file through the native NEC2DX executable and through `antsolve --compat`, both from new directories. Both wrote 603 lines. The program banner, three matrix timing records and the final run time are the only differences. The other 598 lines agree exactly on this build, including the feedpoint data and all 273 pattern rows. This example is separate from the public scores. Other models can pass with small differences in printed values.

The [release verification](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/evidence/rc2/README.md) records the build, the comparison and the commands to repeat it in the research checkout.

## What still differs?

The [public results](qualification.md) include a singular antenna, a
failed ground-table capture and an impedance obtained by dividing by
a vanishingly small current. See [program limits](backend.md#current-scope)
and [saved factors](ngf.md) before using compatibility mode to reproduce
a particular listing.

## What it costs

On one CPU core, [five warmed measurements](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/default/README.md#cost)
gave these median times for the same requested inputs. A solver may add
wire intervals internally. The Yagi objective includes three frequencies.
The last row includes both the objective and all 26 derivatives.

| Calculation | Antsolve | NEC-2 |
| --- | ---: | ---: |
| [Dipole sweep](../examples/dipole_sweep.py), 21 segments | 37 ms | 16 ms |
| [Routed doublet over soil](../examples/routed_doublet.py), 49 segments | 250 ms | 18 ms |
| [Yagi objective](../examples/yagi_rejection.py), 266 segments | 683 ms | 201 ms |
| Yagi objective and gradient | 1.97 s | 0.58 s |

The Yagi gradient used a peak of 2.12 GiB for Antsolve and 0.92 GiB for
NEC-2, including the interpreter and PyTorch. The [same Yagi on four
meshes](yagi.md#changing-the-mesh) shows why a comparison at fixed segment
count doesn’t tell you the cost of reaching a given accuracy.

## Can I trust an optimized design?

Check the gradient on a fixed mesh, then [change the cuts](meshing.md)
with the physical dimensions held fixed. Check [power conservation](diagnostics.md)
and test frequencies and directions outside the objective. On the
[five-variable Yagi](../examples/README.md#yagi-optimization), the mean
gain improves even as gain at the bottom of the band falls. The
[14-element design](yagi.md) adds an independent Fortran run after
rounding the cuts. See the [release guide](release.md) for the checks
you can run on an installed build.
