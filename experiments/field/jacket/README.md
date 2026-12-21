# An insulating jacket that touches the metal

The dielectric starts 2 mm from each feed disk and stops 5 mm short
of each tip. The wire directly under the jacket still carries current.
At either end of the insulation that current must join the current on
the exposed metal and the fields on the dielectric boundary. A single
missing coefficient here can change the feed impedance by thousands
of ohms while total real power still balances.

We used a [surface integral equation](method.md) to check the
[physical feed and finite jacket](protocol.md). The two capped rods
have a 2 mm air gap and measure 500 mm tip to tip. The uniform current
crossing the gap occupies a cylinder of radius 0.5 mm. The jacket runs
from the 1 mm metal radius to 1.5 mm, with relative permittivity
$2.3-j0.05$. Both arms have the same insulation.

## What changes at 285 MHz?

The excitation supplies 1 V peak. Changes take the coated value minus
the physically bare value. Both jackets change together for the
material derivative. The observation direction is $+\hat x$, broadside
to the rods.

| Quantity | [Refined surface result](fine.json) |
| --- | ---: |
| Bare impedance | 72.47114 + j2.19168 Ω |
| Coated impedance | 75.88333 + j23.76313 Ω |
| Change in impedance | 3.41219 + j21.57145 Ω |
| Accepted power | 6.00061 mW |
| Radiated power | 5.96983 mW |
| Heat in both jackets | 30.7826 µW |
| Broadside $F_z$ | −0.285553 − j0.710228 V |
| Impedance slope per unit real relative permittivity | 0.82505 + j7.47948 Ω |

About **0.513% of the accepted power heats the insulation**.
The [independent finite-element calculation](../insulated/level3.csv)
agrees within 1.73 parts per million on all seven comparison quantities.
We recorded both sets of predictions before exchanging results. The
calculations share the same geometry and idealized source. The digits
here describe numerical agreement on that model.

## Independent refinement

Each control changes one aspect of the first grid. The last combines
all three changes. Of the seven comparison quantities, heat shows the
largest relative change from the last grid in each case.

| Grid | Unknowns | Largest change (ppm) | Flux vs heat | Air control, impedance miss |
| --- | ---: | ---: | ---: | ---: |
| [First](pilot.json) | 740 | 1.74 | 0.0443% | 11.00 µΩ |
| [Higher quadrature](quadrature.json) | 740 | 0.81 | 0.0555% | 0.046 µΩ |
| [Finer rims](rim.json) | 842 | 1.65 | 0.0467% | 10.65 µΩ |
| [Closer spacing](spacing.json) | 1,102 | 0.76 | 0.0121% | 1.106 µΩ |
| [Combined](fine.json) | 1,224 | — | 0.0146% | 0.023 µΩ |

We varied the main integration order from 14 to 20 and the gap source
order from 10 to 16. The shortest rim panels went from 10 to 1 µm.
Closer spacing reduced the axial panel limit from 3 to 1.8 mm and
slowed growth away from corners. All [settings](study.py) are fixed.

The final real power balance is within one part per trillion using
interior work. Replacing that work with the [inward flux](method.md#three-power-observations)
leaves a discrepancy of 0.75 ppm of input. The flux check worsens
slightly from the spacing control to the combined grid.

The slope uses a centred difference with step 0.002. At step 0.01 it
changed by 17.2 ppm. A [reciprocal reaction](method.md#slope-and-loss)
using fixed currents gives the smaller-step slope within 0.04 ppm.
The slope magnitude reaches 96.7% of the upper bound from heating.

## A junction that passes a power test

Repeat the [first calculation](pilot.json) with one deliberate mistake.
[Pin the shared current to zero](junction.py) on the junction circle
nearest the feed on both arms. This forces an artificial current node
on continuous metal. The [result](junction.json) is
$45.96-j2694.39$ Ω. Integrated radiation plus interior work still
accounts for the input to within a part in a trillion.

Two other tests expose the mistake.

* With the jacket present, the inward power from the boundary traces
  differs from the interior work by **9.86% of the heat**. With current
  free to cross the junction, the discrepancy is 0.044% on this grid.
* Fill both jackets with air. With the artificial node the impedance
  still misses the bare answer by **3,268 Ω**. With the correct
  connection the miss is 11 µΩ.

The artificial constraint is a diagnostic on this grid. A physical
insulating gap in the metal would require modelling its two faces.

## Reproduce

From a source checkout, use NumPy and SciPy for the calculations and
the Python standard library for the replay. Each record keeps complex
values as real and imaginary pairs.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m unittest experiments.field.jacket.test_jacket experiments.field.jacket.test_projection
python -m experiments.field.jacket.study pilot quadrature rim spacing fine
python -m experiments.field.jacket.junction
python -S -m experiments.field.jacket.compare
~~~

The calculation uses [the previous feed study's ring kernels](../../assembly/feed/method.md)
in homogeneous air and in each separate jacket. It has no exterior
box, absorbing boundary or finite-element mesh. Its symmetry assumes
a centred source and circular cross sections. A practical connector,
feed cable, asymmetric stripping, conducting losses and soil would
change the model.
