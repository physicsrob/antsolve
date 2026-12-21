# How insulation changes the effect of a nearby wall

Cover a doublet and its ladder line with half a millimetre of plastic.
In this 7.1 MHz model **the impedance shift due to the wall gets 32%
smaller, while wall heating at the same voltage rises about 20%**.

Those answers are consistent. At 1 V the insulated antenna accepts
more power. If we instead hold **accepted power** fixed, the fraction
lost in the wall falls by about 1.5%. The [volume calculation](../volume/README.md)
finds the same reversal. These comparisons use perfect metal. Copper
is a separate control below.

## Compare the wall two ways

Use the [installation and criteria](protocol.md) and the
[example geometry](../../../docs/insulated-doublet.md). Subtract a
solution without the wall, keeping soil and insulation. Use the
same drive in both. The surface solver meshes the boundary of the
panel, while the volume solver fills it with polarization cells.
Their wire and jacket model is shared. Without the panel their
impedances differ by $1.7\times10^{-7}$ Ω.

| Quantity at 1 V peak | [Surface](fine.csv) | [Volume](../volume/volume.csv) | Difference |
| --- | ---: | ---: | ---: |
| $\Delta Z$, Ω | −0.243582 + j0.295059 | −0.242858 + j0.294091 | 0.317% |
| Motion slope, Ω/m | +2.66393 − j3.38137 | +2.65545 − j3.36911 | 0.348% |
| Wall heat, nW | 11.4812 | 11.4858 | 0.040% |
| Common current, µA | −0.44114 + j2.14929 | −0.43990 + j2.14478 | 0.214% |
| Differential current, mA | +0.244859 − j1.356332 | +0.244859 − j1.356332 | 0.000035% |

The current cut is 8 m above ground. Take both metal currents upwards,
the nearer leg first. Common and differential currents are the half
sum and half difference. The magnitude ratio is 0.1592% in the surface
solution. Without the wall the common component cancels below $10^{-15}$ A
on the fine mesh. Neither value bounds the current elsewhere along the line.

The two largest faces of the wall are perpendicular to $y$. Increasing
$y$ moves the panel away from the feeder. The surface calculation
uses forward differentiation at the original position. The volume
calculation tests a differentiated reaction against the same motion.

## The wall and the wire together

Write $Z_{J1}$ for the impedance with both jacket and wall.
Use $B$ for bare wire and $0$ for wall removed. At fixed metal
conductivity, form the following combinations **before rounding**
or taking magnitudes.

* $K=Z_{J0}-Z_{B0}$ is the change due to insulation alone.
* $W_B=Z_{B1}-Z_{B0}$ and $W_J=Z_{J1}-Z_{J0}$ are the two wall effects.
* $D=W_J-W_B$ is the discrepancy left if we simply add the bare
  wall effect to the insulated antenna. Here $D$ denotes the bench
  contrast. In the field records `D_re` and `D_im` refer to the
  differential current.

| Fine mesh, Ω | Perfect metal | Copper at 58 MS/m |
| --- | ---: | ---: |
| $K$ | −132.260372 + j212.298644 | −130.678661 + j205.963015 |
| $W_B$ | −0.396878 + j0.399305 | −0.389918 + j0.382610 |
| $W_J$ | −0.243582 + j0.295059 | −0.241371 + j0.285012 |
| $D$ | +0.153296 − j0.104245 | +0.148547 − j0.097598 |

Adding the jacket reduces the magnitude of the wall shift by 32.04%
for a perfect conductor and by 31.63% for copper. With copper the wall
absorbs 9.60 nW on bare wire and 11.52 nW on insulated wire at 1 V,
a 19.98% increase. Per accepted watt this becomes 43.77 and 43.13 µW,
a 1.47% decrease. The [example](../../../docs/insulated-doublet.md#where-does-the-power-go)
also gives the other power channels.

From the guide mesh to the fine mesh $D$ changes by 0.029% with
perfect metal and 0.030% with copper. With perfect metal the volume
method for the wall gives $D$ within 0.300% of the surface result.

The [bench protocol](../bench/README.md) uses these four quantities
to separate the effect of the stock from the wall and its interaction
with the antenna. The calculations assume a 1 V rise distributed over
40 mm of continuous conductor. [Halving that length](../feed/README.md)
changes the feed impedance by 1.73 Ω and the wall shift by 1.723 mΩ.
A physical launcher would need its own calibration.

## Resolution

Read the differences with [check.py](check.py). The relative complex
error uses the magnitude of the difference divided by the reference
magnitude, with the small-signal floors in the [protocol](protocol.md).

* [Guide](guide.csv) to [wire](wire.csv) doubles the path panels
  from 98 to 196 and increases the integration orders from 8 and 6
  to 10 and 7. The wall stays at $8\times1\times16$ divisions.
* [Wire](wire.csv) to [fine](fine.csv) changes only the panel to
  $10\times1\times20$. The mesh concentrates triangles opposite
  the line. Replacing the wall material by air leaves 1.55 mΩ on
  the first mesh and 0.985 mΩ on the last, respectively 0.41% and
  0.26% of the physical wall signal.
* [Angular](angular.csv) raises the highest harmonic around the
  wire from 1 to 2 on the wire mesh. [Ground](ground.csv) raises
  reflection order from 10 to 14 on the fine mesh. The sky and soil
  power integral stays at order 10.
* [Bare guide](bare_guide.csv) and [bare fine](bare.csv) remove the
  jacket at fixed metal radius and panel position. Compare with and
  without the wall for both. [Air in place of plastic](../siteborn/README.md)
  separately checks the transparent limit and the first material derivative.

| What changed | Wall shift | Motion slope | Wall heat | Common current |
| --- | ---: | ---: | ---: | ---: |
| Wire and quadrature | 0.0079% | 0.0086% | 0.044% | 0.014% |
| Panel mesh | 0.064% | 0.247% | 0.235% | 0.012% |
| Angular order | <0.00001% | <0.00001% | <0.00001% | <0.00001% |
| Ground order | <0.000001% | <0.000001% | <0.000001% | <0.000001% |
| Both meshes and quadrature, copper | 0.058% | 0.253% | 0.279% | 0.026% |

The first four rows use perfect metal. The wall mesh has the largest
influence on the wall signal here. Raising angular order tests the
retained moments of the currents. It cannot restore information discarded
by the [projection](../projection/README.md).

Power at the feed is $\Re(1/Z)/2$ in watts. On the fine insulated
PEC case the sky takes 207.095 µW. Propagating and evanescent
components deliver 45.373 and 5.242 µW to soil. The jacket takes
0.638 µW and the wall 0.01148 µW. Among all 22 solutions in this
table and its controls, the largest relative mismatch between feed
power and outgoing power plus heat was $2.19\times10^{-12}$.
A small equation residual and
a closed power budget are necessary checks. Neither determines
how well the wall shift is resolved.

## Copper and design derivatives

The [example](../../../examples/insulated_doublet.py) uses 58 MS/m
copper with a [surface impedance](../../assembly/loss/README.md).
Compare the [guide](copper_guide.csv) and [fine](copper.csv) meshes
and their [bare](copper_bare_guide.csv) [controls](copper_bare.csv).
The [copper volume calculation](../volume/copper.md) keeps both
currents as separate unknowns. The two methods differ by 0.317%
on $W_J$ and 0.299% on $D$, relative to the fine volume result.

With the wall present, differentiate the feed reactance in reverse mode
with respect to thickness and wall position in millimetres. The
wall slope must also agree with forward mode in metres.

| Copper result | [Guide](tolerances-guide.csv) | [Fine](tolerances-fine.csv) |
| --- | ---: | ---: |
| Loaded impedance, Ω | 297.511 − j684.630 | 297.451 − j684.497 |
| Thickness slope, Ω/mm | +299.595 | +299.470 |
| Wall slope, Ω/mm | −0.00325934 | −0.00326781 |
| 0.05 mm thicker, predicted ΔX, Ω | +14.9797 | +14.9735 |
| 0.05 mm thicker, solved ΔX, Ω | +14.5968 | +14.5908 |
| 10 mm farther, predicted ΔX, Ω | −0.032593 | −0.032678 |
| 10 mm farther, solved ΔX, Ω | −0.030370 | −0.030441 |

The larger moves test the usefulness of a tangent over a finite
distance. A [smaller model](../../../tests/joint/test_jacket.py)
compares derivatives through every power channel with centred differences.

## Reproduce

Run from the checkout. The replay uses the Python standard library.
Rebuilding the [volume records](../volume/README.md) is separate.
For the surface runs use the package dependencies and a C++17 compiler.
The optional cache holds raw integral tables on local disk.
Run one label at a time to release memory between models.

~~~sh
python -S -m experiments.sleeve.site.check
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
out=.build/site
cache=.build/site-cache
for case in guide fine wire angular ground copper copper_guide bare bare_guide copper_bare copper_bare_guide
do
    python -m experiments.sleeve.site.study "$out" "$case" --cache "$cache" || exit 1
done
python -m experiments.sleeve.site.tolerances "$out/tolerances-guide.csv" --cache "$cache"
python -m experiments.sleeve.site.tolerances "$out/tolerances-fine.csv" --cache "$cache" --refine
python -S -m experiments.sleeve.site.check --folder "$out"
~~~
