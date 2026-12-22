# A dipole, a reflector and a dielectric cube

**The reflector nearly doubles the detuning from the block.** A lossless
80 mm cube with relative permittivity 2 adds **1.98 Ω** of reactance to
the isolated dipole. With a metal plate behind it, the same cube adds
**3.77 Ω**. Sliding it 10 mm toward the wire raises that to **4.97 Ω**.

![An 80 mm cube slides between a square plate and a driven vertical dipole. Both reactance shifts grow toward the wire, and the curve with the plate stays above the other.](motion.png)

*The [sweep](motion.csv) uses 12 cells across the cube. Open circles show
a repeat at 20. The vertical line is the original position. Labels use
the 20-cell results. The dipole thickness and drive are highlighted for
visibility. The plate is removed in the lower curve.*

This is a numerical experiment in free space. The [specified setup](../../../research/physics/first-experiment.md#fix-the-experiment)
has a 1 mm radius open PEC tube, 500 mm long, driven over its middle
23.81 mm of continuous metal at 299.792458 MHz. A 500 mm square plate
lies 150 mm behind it. The cube starts 34 mm from the wire surface and
35 mm from the plate. Every result compares with air **on the same metal
and drive**. The calculation sits outside both shipped solvers.

## Try a single placement

From a [source checkout with the research dependencies](method.md#run-the-study),
run the [example](example.py) to solve the antenna in air, insert the cube,
then move it 1 mm toward the wire. The program repeats the calculation
with the reflector in place. It leaves the saved results alone.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python -m experiments.physics.joint.example
~~~

The example uses a lossy material and a small $8^3$ grid. With the plate,
the cube adds $1.55+j3.62$ Ω and absorbs 27.93 µW. The local slope
predicts another $0.0894$ Ω of reactance for the move. Solving at the new
position gives $0.0917$ Ω. The slope describes the start of the motion.

To try the lossless material in the figure, pass its relative permittivity
to the same function. For loss, use a negative imaginary part under the
$e^{+j\omega t}$ convention. The [volume table](volume.csv) includes
both the small grid and the finer $32^3$ grid used below.

~~~python
from experiments.physics.joint.example import example

example(2.0)
~~~

## A prediction we could check before loading the antenna

We first computed how the impedance would start to change if the air in
the cube became slightly more polarizable. In the [resolved metal calculation](../plate/README.md)
this requires only the dipole and plate fields. To predict how that slope
changes with position, integrate the fields on two opposite faces.
The [coupled calculation](method.md) instead uses Antsolve's line currents,
a triangular sheet and a volume of polarizable cells.

The table isolates the **plate contribution** by taking the answer with
the plate minus the answer without it. $S$ is the complex input impedance
slope per unit change in relative permittivity at 1. $T$ describes how
$S$ changes per metre of cube translation. Positive $x$ points toward
the wire and positive $z$ runs along it.

| Quantity | Metal fields alone | Coupled derivative | Difference | Combined refinement spread | Without plate–cube exchange |
| --- | ---: | ---: | ---: | ---: | ---: |
| $S$ (Ω) | 0.5326 + j2.2461 | 0.5342 + j2.2488 | 0.134% | 0.248% | 96.7% error |
| $T_x$ (Ω/m) | −2.622 + j13.145 | −2.644 + j13.160 | 0.197% | 0.516% | 62.7% error |
| $T_z$ (Ω/m) | −1.583 + j15.090 | −1.577 + j15.160 | 0.465% | 0.409% | 70.9% error |

Both [prespecified tests](../../../research/physics/first-experiment.md#how-to-disprove-a-candidate)
passed their 1% and 3% targets and the stricter 0.3% and 1% limits on
refinement spread. The $z$ check uses the same method and translation
limits. Its reference was already visible during integration. These
[spreads](comparison.csv) sum changes observed on refinement. They can
underestimate residual bias, as seen for $T_z$. [Individual slopes](air.csv)
agreed to 0.29% or better against the corresponding plate study values.

Omitting direct exchange between the plate and cube still lets the plate
change the antenna current. The last column shows how much that leaves
out. The [bare circular wire reference](../cube/README.md) independently
checks the isolated dipole and demonstrates where an axial field model
begins to fail near a rim.

## Fill the cube and let everything respond

We solved for internal electric fields throughout the block, then repeated
the problem using equivalent electric and magnetic currents on its boundary.
Both calculations let the block change the metal currents until the
coupled equations were satisfied. They share the metal model.

| Relative permittivity | Plate | [Volume ΔZ](volume.csv) (Ω) | [Boundary ΔZ](boundary.csv) (Ω) | Difference | Error from freezing metal currents |
| --- | :---: | ---: | ---: | ---: | ---: |
| 2 | No | 0.5038 + j1.9822 | 0.5040 + j1.9841 | 0.096% | 0.40% |
| 2 | Yes | 0.9599 + j3.7677 | 0.9600 + j3.7694 | 0.045% | 1.89% |
| 2 − j0.2 | No | 0.8069 + j1.9170 | 0.8070 + j1.9190 | 0.096% | 0.41% |
| 2 − j0.2 | Yes | 1.5518 + j3.6350 | 1.5517 + j3.6368 | 0.047% | 1.92% |

The volume calculation uses $32^3$ cells, the boundary calculation 768
triangles. With the plate, the last refinements changed the complex shift
by at most 0.019% and 0.044%, respectively. Refining the wire and plate
together on a fixed $16^3$ grid changed it by up to 0.028%.
In an additional, coarser case at $4-j0.2$, freezing the metal currents
missed 3.94% with the plate.

**One millimetre toward the wire.** At the original position and
$\epsilon_r=2$, the local slope predicts an additional
$0.0093+j0.0911$ Ω per mm with the plate. The boundary solver gives
$0.0093+j0.0912$ Ω per mm. The [translation checks](finite-difference.csv)
rebuild the geometry and solve again on both sides of the starting point.
The [dense PyTorch solve](automatic.csv) checks the derivatives of the
complete coupled equations, including the mixed derivative at zero contrast.

**Where the power goes.** For the lossy cube and 1 V peak with the plate,
the volume calculation gives 1.9004 mW accepted, 1.8724 mW radiated and
28.04 µW of dielectric heating. The remaining discrepancy is 0.0018%
of input. We also [integrated the inward Poynting flux](energy.csv)
around just the cube. On the $8^3$ check mesh it agreed with the
independent loss integral within 0.002% on three integration rules.
Omitting the plate field from this check loses about 16.5% of the heat.

**What a receiver sees.** A [separate plane-wave experiment](receive.md)
reverses the source and observer. In the horizontal polarization the
straight wire contributes zero directly, yet adding the lossy cube
increased the far-field magnitude by about 52% in the chosen direction.
The two models of the solid agreed within 0.15% on the complex field
change and within 0.062% on its material derivative in both polarizations.

## What the model can and cannot resolve

* A second [metal calculation](conductor.csv) allowed arbitrary currents
  on 1,860 edges of a twelve-sided tube in place of 50 wire coefficients.
  With the plate and the same lossy block on a $16^3$ grid, this changed
  the added impedance by 0.053% and its $x$ slope by 0.052%, relative
  to the resolved result. Bare metal impedance with the plate differed
  by 0.40%. On that same faceted metal, retaining the mean and first
  angular harmonic changed the lossy shift by less than 0.000002%.
  The same restriction is much less accurate on [very close pairs](../coupled/README.md).
* With a [graded dielectric](graded.csv), putting the higher permittivity
  on the wire side instead of the plate side raises the added reactance
  from 3.23 to 3.88 Ω on a smaller metal mesh. The units, distribution and
  [material derivatives](method.md#vary-the-material-inside) matter when
  comparing this case to a homogeneous block.
* For a clear material boundary, a fictitious interface in air leaves a
  small residual in the boundary solve. With the plate it falls to
  0.00188 Ω on the finest mesh. We retained that error throughout.
  The volume solve gives exactly zero polarization in air.
* The [sphere](../mie/README.md) has an independent scattering solution.
  The finite cube comparison has no such exact answer. The [corner field](../volume/README.md)
  remains unresolved. These numbers apply to separated objects, this drive
  model and a fixed topology. They establish no accuracy for contact, a
  physical air gap in the antenna, a dielectric coating or soil.

[Equations, evidence guide and reproduction commands](method.md) ·
[All physics studies](../README.md)
