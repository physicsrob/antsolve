# Can we trust the current at the end of a ladder line?

**An impedance check alone can miss a bad mesh.** In a doublet fed by two explicit wires, we reduced the largest sampled power error around the upper bends by 84% at the same panel count. Impedance moved by 0.43 parts per million. Moving one cut per arm reduced the error at the original boundary by 90% and made the worst sampled error 52% larger.

**Current does crowd the inside of a bend.** At a 10 mm bend in 1 mm radius wire the axial surface current was about 1.75 times stronger on the inside than on the outside. The net effect on feed impedance was small. For the doublet, most of the shift in **reactance** came from allowing current to vary around the long, straight feeder conductors. Resolving just the elbows would miss it.

These are numerical experiments on prescribed free-space conductors. The [protocol](protocol.md) records the predictions, the reserved case and the follow-ups. All models start from shareable examples or explicit dimensions. Nothing in the installed solver, its PyTorch derivatives or the NEC-2 compatibility criteria changes.

![The axial current crowds the inside more on tighter bends. Moving one cut per arm displaces and increases a power deficit while smooth spacing reduces it.](bends.png)

*Left, [axial current](evidence/profiles.csv) halfway around a quarter turn at 299.792458 MHz, divided by the magnitude of its complex angular mean. Right, [power leaving a passive box](evidence/transition_cuts.csv) at 7.1 MHz. It should be zero. Dots are sampled box sizes, with lines to guide the eye. The labels give the largest absolute excursions, with sign, among 152 samples per layout from 0.05 to 6 m. Only the interval around the largest excursions is shown.*

## Where should the next cut go?

Two tests follow directly from Maxwell's equations. They detect different problems.

1. **Local power.** A passive volume intersecting a lossless perfect conductor should export zero net real power. Evaluate [Poynting's theorem](local.md) at several boundaries, including positions between cuts. On the 196-panel doublet, the error at 0.72 m fell from −1.50 to −0.15 µW when we moved one cut per arm. At 0.83 m it reached **−2.29 µW**. [Smoothing the spacing](transition.md) instead left a worst sample of **−0.23 µW**. The input was about 179 µW. The abrupt variation tracks a jump in the computed surface charge on a straight span.
2. **Field at the metal.** A perfect conductor should cancel the total tangential electric field. Test it on finer intervals than the solver uses. Our [lower bound on its RMS magnitude](boundary.md) at the lower elbow was 3.39 V/m. Refining just the lower elbows gave 3.44 V/m, with no resolved improvement. Refining just the **adjacent drive** gave 1.82 V/m with fewer extra panels. The upper elbows did respond to local refinement.

The worst measurement tells us where the current fails a test. It need not identify where to spend the next panel. A useful next mesh experiment would compare a change at the flagged patch, one on its neighbor and a redistribution across both. Evaluate every candidate on the same independent, displaced boundaries and field probes. Hold some probes back until selection is complete. Keep mesh selection separate from solving and differentiating.

## How much physics do the extra unknowns buy?

We swept a circular sheet along each centerline and varied the angular representation of current on **the same metal**. Order 0 keeps a uniform axial current. Order 1 adds sine and cosine terms and allows current around the circumference. Higher orders resolve finer angular structure. We also [solved for currents crossing triangle edges](triangles.md) using an independent calculation, and ran [reduced wire controls](wire.md).

The table compares the angular models on a common axial grid within each row. The nominal bend and upper doublet turns have 10 mm centerline radii. The two bottom turns always have 5 mm radii. $Z_m$ is the input impedance at the stated highest order. The last column is the size of the correction still missing at order 1.

| Shape, axial level 4 | $m$ | $Z_m$ (Ω) | $Z_m-Z_0$ (Ω) | $\lvert Z_m-Z_1\rvert$ (Ω) |
| --- | ---: | ---: | ---: | ---: |
| Compact right angle | 4 | 47.32525 + j15.42827 | −0.00585 − j0.13249 | 0.000311 |
| Doublet, 50 mm spacing | 2 | 357.77571 − j932.70190 | −0.01264 + j0.09991 | 0.000085 |
| Reserved doublet, 75 mm spacing, 7.5 mm upper turns | 2 | 351.15670 − j1028.12539 | −0.01625 + j0.04782 | 0.000150 |

[Primary results](evidence/surface.csv) · [Reserved results](evidence/reserved_surface.csv) · [Axial and angular resolution](methods.md#how-stable-are-the-numbers)

The extra digits let us compare *changes*. The absolute impedances have larger mesh uncertainty. For example, the last two order-2 levels on the reserved case differ by 0.0081 Ω in impedance and 0.000072 Ω in the angular correction. The order-1 remainder is **0.297%** of the correction in impedance and **0.303%** in the complex full-sphere pattern. Both passed the [prediction of less than 5%](protocol.md#before-running-the-reserved-case). This is a new combination of dimensions in the same family.

The [triangulated doublet](triangles.md#the-complete-doublet) gave a +0.09761 Ω reactance correction on the 16-sided mesh, close to +0.09976 Ω on the circular surface at the same axial level. Absolute reactance differed by 3.72 Ω. A [separate cross-section test](radius.md) reduced that difference to 0.15 Ω by matching the electrostatic radius. This changes the specified metal. On a [fixed octagon](radius.md#the-static-ordering-failed-on-both-grids), the same electrostatic reasoning failed to predict which change in the triangles would matter most. Preserve both tests.

* **At a sharp turn**, one harmonic can leave a substantial local error. On a 2 mm radius elbow it gave an inside/outside ratio of 4.06. The next five orders brought it to 3.69. The [closed ring](loop.md) provides an independent example of this difference between terminal and local accuracy.
* **On the feeder**, admitting angular terms only near the two ends changed reactance by +0.00076 Ω. Admitting them only on the long paired spans gave +0.10028 Ω, close to +0.09999 Ω with order 1 everywhere. The [regional solves](sensitivity.md) also show why resistance behaves differently. The [infinite-line prediction](tem.md) checks the angular profile away from both ends.
* **With unequal arms**, the explicit feeder carried common-mode current without any special line element. Changing the 10 m / 10 m reaches to 9 m / 11 m brought its spatial RMS to **23.7%** of the differential component. Interchanging the arms reversed the common current at mid-line and preserved impedance. An [optimization based only on impedance](sensitivity.md#what-a-symmetric-objective-cannot-see) can be insensitive to first-order imbalance.
* **At a three-way joint**, the [60° fan](triangles.md#two-three-way-junctions) exercises a sharp, welded union. The edge and [wire](fan_wire.md) models both enforce current continuity. They still differ on impedance. The physical joint matters and the absolute surface result is still moving under refinement.

## What the experiment establishes

For this family, the first angular harmonic is worth testing in a cheaper wire model. Keep higher harmonics available in the reference, especially at tight turns. The [independent numerical checks](triangles.md), [straight controls](methods.md#checks-on-the-operator) and [design derivatives](sensitivity.md#differentiating-the-design) support comparing angular corrections. They give no measurement uncertainty for a real antenna.

The calculations use open-ended, perfectly conducting tubes. The prescribed electric field integrates to 1 V along continuous metal. We rounded the bends, moved the compact bend’s 25 mm drive and shortened the nominal doublet’s drive from 50 to 40 mm. This does **not** establish the right answer for the [sharp-corner doublet](../../compatibility/validation/log.md#local-power-balance-at-the-feeder-bends), a physical balun, a real feed gap, a solder fillet or ground. The best next physical comparison would control the feed and seam geometry on a measured fixture.

## Reproduce

From the checkout root, run `make test-bends` with the [two Python environments and C++ compiler](methods.md#reproduce-the-study). The [replay script](replay.sh) regenerates the tables independently of the tests. See the [table guide](methods.md#table-guide) to rerun only a particular experiment.
