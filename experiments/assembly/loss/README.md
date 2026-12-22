# How much heat does the round wire dissipate?

**At 7.1 MHz, two 2 mm copper wires with a 0.2 mm gap dissipate 0.254 W/m
with opposite currents and 0.145 W/m with equal currents.** Each carries
one peak ampere. Keeping the isolated-wire impedance for every angular
current underestimates the opposite-drive heat by 2.16% and its rate of
change with spacing by 5.35%. Resolving nine angular harmonics of the
metal response reduces those errors to 0.023% and 0.28%.

This is a cross-sectional test of the [installed operator](../../../antsolve/solvers/joint/loss.py).
The wires are straight and infinitely long. The current on each has a fixed
complex mean. The surface currents redistribute in response to the other
wire. The comparison uses an independent [diffusion calculation](../../physics/loss/method.md#two-solid-parallel-conductors)
inside both wires and a separate integral of the heat throughout the metal.
The [finite pair](../../joint/wire_modes/README.md) poses a different question
with a voltage source, wire ends and radiation.

## Controls at a 0.2 mm gap

Let $x=D/(2a)$ be the axis spacing in diameters. Here $a=1$ mm and $x=1.1$.
Use nonmagnetic material at 58 MS/m and peak phasors. Heat is the sum for
both wires per metre of line. Its derivative is per unit $x$ at fixed
radius, conductivity, frequency and currents. Divide by 0.002 m to express
it per metre of displacement. The table gives reference values and absolute
relative differences for the nine-harmonic calculation.

| MHz | Currents | Heat (W/m) | Slope (W/m) | Heat error | Slope error |
| ---: | :--- | ---: | ---: | ---: | ---: |
| 1.75 | Opposite | 0.12113 | −0.39475 | 0.0102% | 0.131% |
| 1.75 | Equal | 0.07268 | −0.01835 | <0.001% | 0.0018% |
| 7.1 | Opposite | 0.25404 | −0.95348 | 0.0228% | 0.279% |
| 7.1 | Equal | 0.14506 | −0.03649 | <0.001% | <0.001% |
| 26.42 | Opposite | 0.50039 | −2.01136 | 0.0321% | 0.382% |
| 26.42 | Equal | 0.27862 | −0.06995 | <0.001% | <0.001% |
| 1,800 | Opposite | 4.21635 | −18.08945 | 0.0432% | 0.498% |
| 1,800 | Equal | 2.29024 | −0.57394 | <0.001% | 0.0021% |

Across these eight controls and four [wider comparisons](pair.csv) at
$x=2$ and 25, moving from eight to nine harmonics changed heat by at
most 0.061% and slope by 0.588%. Both are below half of their respective
1% and 3% comparison budgets. The 72-to-96 harmonic reference moved by
less than $8\times10^{-8}$ relative even including the tighter gaps below.
Perturbing the spacing by $5\times10^{-5}$ times the gap checked the
differentiated calculation to within $5.3\times10^{-9}$ relative.

**At a 20 µm gap this resolution fails.** With opposite currents at 1.8 GHz,
the gap still spans 12.84 skin depths. Nine harmonics underestimate
heating by 15.2% and the magnitude of its slope by 53.0%. At 26.42 MHz,
the errors are 7.37% and 31.9%. The gap in skin depths alone cannot tell
us whether angular crowding has been resolved. Check the spacing derivative
separately when optimizing placement.

## One wire and a circulating current

At 7.1 MHz the [isolated wire](wire.csv) has internal impedance
$0.112026+j0.110628$ Ω/m. The planar skin formula misses the resistance
by 1.24%. Even with the correct axial mean, giving that same resistance
to a uniform circulation underestimates its heat by 2.43%. The installed
axial response through order nine agrees with scaled Bessel calculations
to within $7\times10^{-16}$ relative at all four test frequencies.
A radial integral of the volume loss for uniform circulation agrees with
the installed operator to within $6.1\times10^{-12}$ relative.

## What these checks establish

The [method](method.md) assumes a solid, nonmagnetic cross section and
slow longitudinal variation on the scale of a skin depth. The solver checks
the radius, inside bend radius, electrical size and conductivity. For a
hollow conductor confirm that the wall spans many skin depths. The model
has no bore or separate inner surface. Bends use a local approximation.
Thin walls, open rims, rapid axial variation and material joints need
their own validation. The [bend test](../../../tests/joint/test_loss.py)
checks integration of the chosen approximation against a sampled surface
integral. A three-dimensional diffusion calculation near the bend remains
open.

## Reproduce

The [saved-data check](check.py) uses the Python standard library.
The [study](study.py) also uses NumPy, SciPy and PyTorch. From the repository
root run the following commands.

~~~sh
python -m experiments.assembly.loss.check
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m unittest tests.joint.test_loss
python -m experiments.assembly.loss.study /tmp/round-loss
python -m experiments.assembly.loss.check /tmp/round-loss
~~~
