# What does a power check miss at a physical feed?

Changing the radius of the current crossing a 2 mm air gap from 0.25 to
0.75 mm changes the **loaded minus bare admittance by 2.17%**. Its real
part falls by 16%. Every piece of metal and dielectric stays fixed.

At 285 MHz, drive two flat-ended rods of radius 1 mm and overall length
500 mm. The current is uniform over the chosen circular area and flows
along the rod axis. Fit a lossy collar around the gap, leaving 0.05 mm
of air to the rods. Measure the change when the collar is present.
These are the same [controls](../../physics/feed/README.md) as in the
earlier finite-element calculation. Here a new [surface integral
calculation](method.md) includes the four end disks, the current in the
gap and both fields on the dielectric boundary.

| Source radius | Bare impedance (Ω) | Change in impedance (Ω) | Change in admittance (µS) |
| --- | ---: | ---: | ---: |
| 0.25 mm | 72.47127 + j2.68821 | −0.0084522 − j0.1399123 | 3.5234 + j26.4224 |
| 0.50 mm | 72.47115 + j2.19173 | −0.0084522 − j0.1399121 | 3.1628 + j26.4800 |
| 0.75 mm | 72.47095 + j1.90130 | −0.0084521 − j0.1399117 | 2.9513 + j26.5103 |

The effect of the collar on impedance barely moves. The bare reactance
moves by 0.787 Ω. That change survives in both factors in the denominator

$$
\Delta Y=-\frac{\Delta Z}{Z_{\rm bare} Z_{\rm loaded}}.
$$

A constant shunt admittance would cancel exactly in this measurement.
For a physical gap, specify where current flows and pair it with voltage
obtained from the work of the **total** electric field.

## A deliberately wrong voltage

Take 1 A peak in the 0.25 mm source. Its direct contribution to the
voltage in free space, including the charges where it ends, is
$0.00285-j63183.87$ V. Currents induced on the metal cancel nearly
all that reactance. The bare source supplies 36.2356 W and 1.3441 var.
With the collar, 36.2254 W radiates and 6.054 mW heats the dielectric.

Drop the direct term from the work, leaving all induced currents and
fields unchanged. The real power balance moves by only **39 parts per
million**. The predicted admittance change collapses from 26.66 µS in
magnitude to 0.000035 µS. A 0.1% real power test would pass.

An [independent check of reactive work](method.md#why-one-combination-cannot-radiate)
mixes two sources so their fields vanish outside the gap. The predicted
voltages depend on the disks and the forced current alone. The largest
voltage discrepancy across two such mixtures, all three tests and both
collar states is 0.51 nV at 1 A. This checks a cancellation within the
model. It does not establish absolute impedance accuracy.

## Optimizing the source radius

For this ideal drive, the [exact derivative](method.md#differentiating-the-source-radius)
needs only the impedance, frequency and gap geometry. At a radius of
0.5 mm the slope of the admittance change is −1.0423 + j0.1558 µS/mm.
Integrating the derivative from the smallest radius recovers all four
remaining impedances within 1 nΩ. Varying a physical connector would
also change its metal boundaries.

## Independent comparisons

| Quantity | [Refined calculation](fine.json) vs finite elements | Change from [nominal](nominal.json) |
| --- | ---: | ---: |
| Complex impedance | 0.844 mΩ | 0.276 mΩ |
| Loaded minus bare admittance | 7.49 ppm | 1.32 ppm |
| Heat at 1 V, 0.5 mm source | 4.76 ppm | 1.91 ppm |
| Arm cube, material and position sensitivities | 0.0147% | 0.00082% |
| Feed cube, material and position sensitivities | 0.137% | 0.00145% |

The 318 meridian panels carry 914 unknowns. Separate changes in
[rim resolution](rim.json), [panel spacing](spacing.json) and
[integration](integration.json) move the admittance change by at most
6.81 ppm. The radiated and absorbed power matrices sum to the work
matrix within $6\times10^{-14}$ relative. Integrating the inward
Poynting flux independently recovers heating within 0.20 ppm.

The full dielectric calculation uses rotational symmetry and the outgoing
three-dimensional Green function. The tests on off-axis cubes integrate
only the first material variation at air contrast and its position
derivative. A finite off-axis scatterer, cable return, solder joint or
balun would require additional modeling. Reinterpreting the width of a
voltage span on unbroken metal as an air gap would change the model.

## Reproduce

The [protocol](protocol.md) sets the comparisons. Run from a source
checkout with NumPy and SciPy. The last command uses only the standard
library and saved records.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m unittest experiments.assembly.feed.test_kernel
python -m experiments.assembly.feed.study nominal rim spacing integration fine
python -m experiments.assembly.feed.compare
~~~

Each JSON record stores complex numbers as real and imaginary pairs.
Rows and columns follow source radii 0.25, 0.5 and 0.75 mm. The source
matrix gives direct voltage per ampere before any induced fields.
The impedance matrices are in ohms and the power matrices in W/A² for
peak currents. Cube entries give the admittance slope in S per unit
relative permittivity and its position derivative in S/m.
