# What each physics experiment established

[Overview](README.md) · [Original research questions](../../research/physics/README.md)
· [Recompute the main comparisons](check.py)

The central question is **when the simpler space of allowed currents
stops being adequate**. The most helpful comparisons hold everything
else fixed. On the same conductor geometry, remove angular currents
and put them back. On the same wire matrix, change only the reflected
field. For the same dielectric, solve on the boundary and in the volume.

An exact solution of a simpler problem, agreement between two numerical
models, and comparison with a measured antenna answer different questions.
The evidence below distinguishes them. None of the experiments changes
what either shipped solver accepts.

## When would I let an optimizer use a result?

* **Test the direction of change.** A centered perturbation can verify
  the derivative of the discrete solve. Repeat it with a different
  resolution or a separate physical reference. The [layered sphere](layers/README.md)
  passes the first check even when the coarse grid predicts the wrong
  sign for the imaginary part of a slope.
* **Look where the current must flow.** On a perfectly conducting
  surface away from the drive, the tangential electric field must vanish.
  Test it against current variations omitted from the solve. On the
  [doublet](doublet/passive.md) a higher angular test located an error
  missed even by the comparison solution. The test can guide a separate
  mesh refinement step. It gives no guarantee on a port quantity.
* **Make an object disappear.** Set a solid's permittivity to that of
  its surroundings. The port response must revert to its original value.
  On a transparent boundary the equivalent currents are known from the
  bare fields, which gives a local test of resolution.
* **Check more than one drive.** Exchange transmitter and receiver.
  For a passive multiport, the Hermitian part of the admittance matrix
  must be positive semidefinite. A [combination of sources](attachment/README.md)
  exposed a negative accepted power hidden by the individual drives.

We put those ideas to a [blind test](offset/README.md) with a tilted
dipole extending past a plate edge. Independent predictions using
a [line and triangles](offset_line/README.md) and a
[circular tube and rectangles](offset_tube/README.md) differed by
0.28% in impedance and 1.19% in the two-component field. Moving
the plate gave slopes differing by 0.15% and 1.61%, respectively.
Both models were more sensitive to the rim mesh than to the last
wire refinement. This is a useful implementation test for Antsolve.

## Can we model a real piece of metal?

| Study | What the experiment says |
| --- | --- |
| [Open disk](disk/README.md) | The magnetic patch model gives the wrong small-disk scaling. The electric equation on edge currents matched the analytical series within 0.29% in scattering and 0.30% in its radius derivative on the finest grid. |
| [Wire and reflector](reflector/README.md) | On the public Gray-Hoverman at 300 MHz the wire and sheet separately radiate 18.46 and 10.49 mW. Interference contributes −25.79 mW. Only their coherent sum approaches the 3.16 mW input. |
| [Wire 15 mm from a reflector](clearance/README.md) | Grading a 16 × 16 plate only at the rim gave −16 Ω/m for the reactance slope. Concentrating rows under the wire as well gave +825 Ω/m. A circular tube and rectangular plate functions gave +833 Ω/m. |
| [Current spreading across a box](attachment/README.md) | Restoring the missing contribution to the far field left 3.03% excess radiation. The original terminal matrix permits a combination of drives with negative accepted power. A separate shorted cavity supplies an exact passive joint test. |
| [Resolved bond](bond/README.md) | Sharing the tube rim with the hole in the roof restored positive work on all three drive combinations tested through the full matrix. Even the weakest mixture balances to about 1 ppm. The predicted 11.45 mS base susceptance still misses the experimental curve near zero. |
| [Closed sphere](closed/README.md) | Near an interior resonance a narrow spurious response escaped the power check. At $ka=2.744$ even an apparently accurate backscatter value can have the wrong slope. A second mode escapes a field probe at the center. |

**Decision.** Begin with separated wires and open, perfectly conducting
sheets with known edges. A bonded rim requires current continuity. A
closed body requires a formulation that controls interior resonances.
A point and a normal are insufficient to reconstruct a physical sheet
when the original contour is unknown.

## How much of a wire needs a surface?

| Study | What the experiment says |
| --- | --- |
| [Infinite parallel cylinders](pair/README.md) | A shape exact for opposite currents can overestimate a spacing derivative sevenfold for in-phase currents with a displaced return. |
| [Finite two-wire line](coupled/README.md) | At 1.1 diameters between axes, uniform current gives 94.89 Ω. Admitting two shapes around each tube gives 53.39 Ω on the same axial space. The finite-drive transmission line gives 53.39 Ω. This is an inferred line impedance. |
| [Elbows and welded branches](bends/README.md) | Releasing additional harmonics on an elbow alone left 122 µV of local error. Extending them 5 mm along each straight brought that to 1.28 µV on the same surface. |
| [Unequal-arm doublet](doublet/README.md) | A current sample taken on the same side of both feeders gave a false common signal. Pairing opposite flanks cut the error from 29.85% to 0.0802% in the 5 mm arm exchange. Use the mean around each conductor. |
| [Reduced doublet solve](doublet/reduction.md) | A 9 m / 11 m antenna with a 14 m feed line needed 1,901 coefficients in one reduced comparison against 2,933. The largest local discrepancies followed the transition to the restricted basis. Assembly still uses the full matrix. |
| [Local field test](doublet/passive.md) | Testing tangential electric field around the feeder located the worst ring in 12/12 comparisons on the reserved doublet with paired current profiles and 6/8 with ordinary first harmonics. It cannot see a pure potential gradient or bound the error in current. |
| [Telescoping dipoles](tube/README.md) | Antsolve's largest resonance error was 0.0333% on five shapes and two meshes against resolved shoulders. Near a shoulder the local field is more demanding. |
| [Electrically small loops](small/README.md) | A weak current at 749.5 Hz differed by 56% despite agreement of radiated and accepted power to fourteen places. Testing circulation directly isolated the unstable subtraction. |
| [Solid and hollow conductor loss](loss/README.md) | The historical skin-effect switch produces a 0.595% input resistance step on a small loop. A smooth diffusion calculation removes it. Proximity heating depends on drive as well as separation. |
| [Insulating jackets](jacket/README.md) | A local correction can give a negative electrostatic energy. The cylindrical kernel works on a long uniform sleeve. At a termination the model and fixture matter. The finite calculation resonates at $L/\lambda=0.4226$ against about 0.436 on the measured curve. |
| [Physical feed gap](feed/README.md) | An electrostatic and series correction brought the distant block's admittance slope within 0.134% for a 23.81 mm span. Near a 2 mm gap it still missed a tiny test volume's slope by 50.47%. |

**Decision.** Preserve independent currents on each wire. Use extra
angular functions on closely spaced runs, across bends and beyond the
junction. Check the affected observable at the transition. The reported
distances come from particular geometries. An ideal voltage across a
continuous span and a generator driving two physical ends remain
separate reference problems.

## What changes when we add a solid?

| Study | What the experiment says |
| --- | --- |
| [Bare field near the dipole](cube/README.md) | At 1 mm clearance near an open end, averaging the field over source rings cut the axial motion error from 6.74% to 0.113% against a circular tube. |
| [Reflector contribution](plate/README.md) | A resolved metal calculation in air predicts how the cube starts to detune the antenna. Removing the plate's field while retaining its influence on the wire misses 97% of its contribution. |
| [Analytical sphere loading](mie/README.md) | Let a nearby dielectric sphere polarize analytically. Freezing the wire current misses 3.47% of the complex change in the close case. Assuming mirror symmetry misses 1.71%. |
| [All wire modes](sphere_matrix/README.md) | The sphere can give a feed shift within 1% while missing the full wire interaction matrix by 10.8%. Grading the sphere mesh and correcting its shape reduced the matrix discrepancy to 0.034%. |
| [Boundary currents](boundary/README.md) | The two equivalent surface currents reproduced point-dipole loading by a sphere within 0.11% and two sensitivities within 0.26%. Close to a cube, the mesh needs resolution near the observer. |
| [Volume polarization](volume/README.md) | Surface and volume predictions agreed to 0.14% in the field 1 mm from a face center after local refinement. Near a corner they still differed by 1.50%. Omitting a self term increased heating by 84% while conserving energy. |
| [Coupled antenna](joint/README.md) | With the reflector and a lossless 80 mm cube the impedance change is $0.960+j3.768$ Ω. At the starting position, moving it toward the wire changes reactance by 0.091 Ω/mm. |
| [Reception and radiation](joint/receive.md) | Both linear polarizations and their material slopes passed the independent source-reversal and cross-method checks. Omitting radiation from the block misses 55–73% of its effect. |
| [Graded cube](joint/method.md#vary-the-material-inside) | Reversing a permittivity gradient at fixed mean changed added reactance from 3.23 to 3.88 Ω. A centered perturbation checks all 3,456 material sensitivities together on a fixed grid. |
| [Three dielectric layers](layers/README.md) | The phase of a quadrupole changes rapidly near 900 MHz. A 40³ grid still misses the shape derivative for moving the internal 70 mm interface by about 26%. A checked derivative of a discrete model can point in the wrong direction. |
| [One-metre cube](ilic/README.md) | At 265.67 MHz a graded volume calculation gives $2173-j537$ Ω. The last mesh step moves it 2.23 Ω. The independently [read graph](figure6/README.md) gives about $2410-j472$ Ω. This figure compares computational methods. |
| [Independent cube surface](peak/README.md) | On the same wire, 4,680 surface coefficients after symmetry reduction give $2174-j538$ Ω. On a coarse mesh the conductance change is highly sensitive to transverse resolution. This identifies a mechanism in our own model. The paper's hybrid method uses different equations. |

**Decision.** The homogeneous solid with positive clearance is the
simplest next material capability. Keep the boundary and volume
formulations independent for comparison. A table of feed values alone cannot establish local accuracy. For optimization, distinguish
changing material within fixed cells, moving a whole body and moving an
interface through the cells.

## What changes when the medium extends to infinity?

| Study | What the experiment says |
| --- | --- |
| [Immersed dipole](immersion/README.md) | In the lossy example 29.4% of accepted power crosses a sphere at 0.35 m and 13.74% at 0.8 m. Integrated material heat between those spheres accounts for the decrease. Report the observation radius. |
| [Ground reflection for known currents](earth/README.md) | A 0.35% error in complex reaction can hide a 39.7% error in work. The direct integral and finite-radius image terms isolate separate sources of bias. |
| [Driven low wire](lowwire/README.md) | All five cases appeared converged by mesh refinement. Antsolve missed impedance, field and sky-power targets in four. With the direct circularly averaged reflection, all five met those targets. Clearance was positive and current uniform around each ring. |
| [Ground stake](stake/README.md) | For one perpendicular bare crossing the tube and capped finite-element solutions differed by 0.122% in impedance. Enforcing equal slopes radically changed the local current derivative yet moved impedance only 46 µΩ. |

**Decision.** Develop free-space and reflected interactions separately.
For a buried wire, model transmission across the interface and current
leaving the metal. A low horizontal wire above ground cannot validate
either part of that problem.
