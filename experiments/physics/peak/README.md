# Which calculation should we trust near 266 MHz?

**Two ways to model the dielectric differ by 1.49 Ω, about 0.067%
of the loaded impedance.** Both are roughly 245 Ω away from the published
symbol. A controlled experiment on the cube surface shows that resolving
the narrow strip facing the wire can shift the prediction by over 150 Ω
while power still balances to a part per million.

This follows [the original proposal](../../../research/physics/dielectric-boundaries.md#tests-that-decide)
at the **single** inferred frequency of 265.6667 MHz. Keep the same
[sixth-degree wire and point generator](../ilic/README.md) as the volume
calculation. The 1 m open metal tube has diameter 1 mm, with its axis 10 mm
from the nearest face of a 1 m cube of relative permittivity 2. Report
$\Delta Y=1/Z_{\rm loaded}-1/Z_{\rm bare}=\Delta G+j\Delta B$ for the cube
added to the bare wire. The bare value is $2424.45+j317.10$ Ω.

| Calculation | Loaded impedance (Ω) | ΔG (µS) | ΔB (µS) |
| --- | ---: | ---: | ---: |
| [Published graph, wider reading estimate](../figure6/README.md) | ≈2410 − j472 | −34.86 to 13.87 | 114.33 to 174.93 |
| [Graded volume, level 10](../ilic/loaded.csv) | 2172.78 − j536.96 | 28.22 | 160.23 |
| [Graded surface, quadratic, 2,992 unknowns](results.csv) | 2173.72 − j538.04 | 27.95 | 160.34 |
| Graded surface, cubic, 4,680 unknowns | 2173.76 − j538.08 | 27.94 | 160.34 |

The volume and surface solvers use **different dielectric equations,
different wire-to-cube field integrals and different quadrature**.
They share the bare metal calculation, uniform ring assumption and physical
dimensions. The last mesh changes are 2.23 Ω for the volume and 0.89 Ω
for the cubic surface. Those are observed changes, with possible common
bias. None of the four rows is a measurement.

## An artificial cube in air

Leave the boundary mesh in place and change the relative permittivity to
one. Maxwell's equations then give an exact target. The interface should
produce zero impedance change at the antenna. Its equivalent electric
current should equal $\hat n \times H_{\rm wire}$ on that same surface.
These independent checks expose different errors.

Start with 24 squares of side 500 mm, using polynomial current order four.
This matches the exterior mesh and order of
[Ilić et al., model B, pp. 1456–7](https://www.engr.colostate.edu/~notaros/Papers/2009_Higher%20order%20hybrid%20FEM-MoM.pdf#page=5).
Our [surface equation](method.md) gives 1,536 coefficients before
reflection symmetry, 384 after. The paper couples the surface to a
finite-element interior. Our interior uses the same boundary and its
own Green function.

With the dielectric present, our coarse model gives **2330 − j466 Ω**
and **7.13 + j135.58 µS**. Both components of the change in admittance
lie inside the wider graphical estimates. Its accepted and radiated power
agree to 0.50 parts per million. Yet it predicts **−21.21 + j17.40 µS**
even in air. Increasing the integration orders shifts the loaded result
by only 0.000061 Ω. The dominant error here survives accurate quadrature.

## Where the extra cells matter

Take the wire along $z$ with the cube to its right along $x$. At $z=250$
mm, integrate the axial equivalent current across $|y|\le10$ mm on the
face nearest the wire. For this [local check](strip.csv) hold the wire
current at its bare value and keep the cube transparent. Divide by the
complex wire current at that height. Direct integration of the physical
ring field gives **−0.24989 + j0.00017 A/A**. Only the in-phase part is
shown below. The conductance columns are from [separate coupled solves](results.csv)
with the wire free to respond.

| Change from the 24-square mesh | Reduced unknowns | Strip (A/A) | Air ΔG (µS) | Loaded ΔG (µS) |
| --- | ---: | ---: | ---: | ---: |
| Original | 384 | −0.0990 | −21.21 | 7.13 |
| Double divisions in depth $x$ | 640 | −0.0991 | −21.02 | 7.32 |
| Double divisions along wire $z$ | 640 | −0.0996 | −20.86 | 7.35 |
| Double divisions across wire $y$ | 640 | −0.1589 | −7.65 | 20.73 |
| Move those $y$ cuts closer, first at ±159 mm | 640 | −0.1998 | −2.66 | 25.63 |
| Four graded cells per half in $y$, first at ±35.5 mm | 1,152 | −0.2467 | −0.53 | 27.63 |
| Quadratic graded reference | 2,992 | −0.2518 | −0.003 | 27.95 |

The three equal-cost refinements isolate a **transverse resolution
problem**. Changing the cuts across the projected wire recovers most of
the missing conductance. Axial resolution still matters for susceptance.
The 1,152-coefficient case gives 169.85 µS. Doubling its axial divisions
lowers that to 161.73 µS.

This demonstrates a plausible mechanism in **our** calculation. The
uniform order-four result still misses the plotted impedance by 80 Ω.
The published wire kernel, exact generator and original numerical data
are unavailable here. Repeating the authors' hybrid method with a
transparent cube and with smaller panels across the wire would distinguish
this explanation from differences in the models. A useful test on another
antenna is to compare the transparent boundary current with the bare
near field locally before relying on a loaded prediction.

[Equations and numerical controls](method.md) ·
[Related plate experiment](../clearance/README.md)

## Reproduce

Use NumPy and SciPy from the checkout root with one BLAS thread. The
five tests run the small order-four example and check the stored
comparisons. The next two commands regenerate the two full tables. The
largest case used about 880 MiB on the development host.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m unittest experiments.physics.peak.test_peak
python -m experiments.physics.peak.study > /tmp/results.csv
python -m experiments.physics.peak.strip > /tmp/strip.csv
~~~

For just the four equal-cost changes, use
`python -m experiments.physics.peak.study uniform-x uniform-y uniform-z local-y`.
