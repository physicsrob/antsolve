# How much does the other jacket matter?

At **2.4 mm centre spacing**, treating the insulation on each wire in
isolation misses the differential characteristic impedance by **10.44%**.
At 5 mm spacing the discrepancy falls to **0.69%**. The close pair has
only 0.1 mm of air between its jackets. The field is stronger on the
facing surfaces and polarizes each jacket unevenly.

These are [calculations](results.csv) at 10 MHz for two parallel,
perfectly conducting wires in air. The metal radii are 0.5 and 0.8 mm,
the jacket radii are 1 and 1.3 mm, and the relative permittivities are
$2.3-j0.04$ and $4-j0.16$. Both columns of heat assume **2 V peak**
between the conductors.

| Centre spacing | Capacitance, pF/m | Characteristic impedance, Ω | Jacket 1, µW/m | Jacket 2, µW/m |
| ---: | ---: | ---: | ---: | ---: |
| 2.4 mm | 39.071 − j0.463 | 112.949 + j0.670 | 26.70 | 31.52 |
| 5.0 mm | 16.875 − j0.056 | 220.399 + j0.364 | 3.54 | 3.47 |

The [isolated correction](../../physics/jacket/README.md#what-a-second-wire-changes)
adds the radial voltage drop through each annulus to the bare two-wire
solution. The [replay](check.py) reports $|Z_\mathrm{isolated}/Z_0-1|$.
The [solver](../../../antsolve/solvers/coated/_section.py) matches the
angular dependence of the potential and electric displacement on both
circles. The [derivation](method.md) gives the equations for unequal
conductors, a vanishing material contrast, and dielectric heat.

## Independent numerical check

Before comparing predictions, both calculations fixed their
[geometries and criteria](../cross/protocol.md). The
[angular calculation](study.py) used the first passing order under the
[refinement rule](protocol.md). The
[finite-element reference](../cross/README.md) mapped the exterior to a
bipolar strip and the two jackets to log-polar coordinates. The two calculations
were recorded in separate commits before comparison.

All 48 comparisons on six cases passed. The largest relative differences
were $9.2\times10^{-11}$ for complex capacitance,
$8.1\times10^{-10}$ for individual jacket heat and $3.5\times10^{-9}$
for the capacitance slope with spacing. Each occurred on the 20 µm air
gap with a high-permittivity jacket. These values measure disagreement
between two calculations of the same transverse problem. They are
independent of the separate question of propagation in a finite line.

The [refinement history](refinement.csv) includes the first rejection.
At 64 harmonics the closest pair gave a $2.85\times10^{-7}$ maximum
change, above the $10^{-7}$ limit. At 128 it fell to
$1.58\times10^{-12}$. All other coated pairs passed at 64. Two bare
wires use the analytic image solution. Among the accepted predictions,
the largest linear residual was $1.40\times10^{-15}$. Agreement between
the loss from terminal work and the two area integrals was within
$5.3\times10^{-16}$ relative. This last check shares one set of fields.

The [unit tests](../../../tests/coated/test_section.py) cover the closed
form for two unequal bare wires, the image-field energy of a transparent
jacket, weak loss, exchanging the wires, and power decay along the line.
They compare automatic derivatives with perturbations of both core radii,
both jacket radii, spacing, both complex permittivities and frequency.

## Scope

The output is the differential mode of a uniform infinite pair. A
nonmagnetic concentric jacket can touch its metal core. Keep a positive
air gap between the two outer surfaces. Use positive real permittivity
and nonpositive imaginary part with the $e^{+j\omega t}$ convention.
For a frequency sweep supply the material at each frequency. A live
material model can carry its own derivative.

The bare homogeneous problem has a TEM mode. With unequal media the
solver makes a quasi-TEM approximation and restricts the largest
material wavenumber magnitude times axis spacing to 0.3. This defines
the intended small cross sections. The study provides no measured or
full-wave bound on longitudinal dispersion. It omits ohmic loss,
terminations, common-mode return paths, nearby ground and radiation.

## Replay

From the checkout root run the stored checks with the standard library.
For a fresh capture use the normal PyTorch installation. No surface
compiler or SciPy is needed.

~~~sh
python -m experiments.lab.transverse.check
python -m experiments.lab.cross.check experiments/lab/transverse/results.csv

export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python -m unittest tests.coated.test_section
out=$(mktemp -d)
python -m experiments.lab.transverse.study "$out"
python -m experiments.lab.transverse.check "$out"
python -m experiments.lab.cross.check "$out/results.csv"
~~~
