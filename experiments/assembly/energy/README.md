# Which block takes the power?

Holding the solved currents fixed, dropping the other block's field from
the heating calculation changes the answer by **about 2%**. The error
can have opposite signs in the two blocks. That makes the total an
incomplete check on how the solver divides the power.

## Local and global accounting

Let $u_i=(J_i,M_i/\eta_0)$ denote the equivalent currents on block $i$.
For peak phasors, the [local calculation](../../../antsolve/solvers/joint/power.py)
uses the incident field $b_i$ tested against the electric and magnetic
basis functions. It includes the external wave, if any, and the fields
of every other object, including the other block.

$$
P_i = \tfrac12\operatorname{Re}(u_i^H b_i) - P_{\mathrm{sca},i}.
$$

Only block $i$ radiates in the calculation of $P_{\mathrm{sca},i}$.
Its interference with other sources already contributes through $b_i$.
For the complete assembly, add all the outgoing **complex fields**
before integrating their intensity.

The [study](study.py) checks each block twice using the solved currents.

1. Sample the fields of the other sources directly on the block's
   triangles. Integrate $\tfrac12\operatorname{Re}(J_i^*\cdot E+
   M_i^*\cdot H)$ with a separate six-by-six Gauss rule per triangle.
   Subtract the same scattered power. This bypasses the assembled
   interaction matrices when evaluating the incident work.
2. Integrate the inward Poynting flux in air through a 420 mm cube
   centered on the block. Include the fields of every body and the
   incident wave. Compare 10 and 18 Gauss points per axis per face.

## A small example

At 55 MHz a 280 mm square conducting plate in the xy plane is centered
at $(80,-60,-440)$ mm. Its single shared diagonal carries current.
Use a 1 V peak drive with uniform impressed field $(2,-1,0)$ V/m.
For reception use a shorted feed and a wave arriving from $(2,-1,2)/3$
with peak electric field $(1+2j,2+4j,0)$ V/m at the origin.

| Cube | Center in mm | Side | Relative permittivity |
| --- | --- | ---: | ---: |
| A | (−260, 40, 100) | 220 mm | $2-0.2j$ |
| B | (290, −60, 20) | 240 mm | $3-0.1j$ |

Two triangles per cube face keep this a 73-unknown check. The
[measurements](power.csv) hold the mesh fixed and use order 8 for
the reaction matrices and far sphere.

| Excitation | Block | Apparent heat | Change after omitting neighbour |
| --- | --- | ---: | ---: |
| Voltage | A | 0.3239 nW | +0.95% |
| Voltage | B | 0.3379 nW | −2.20% |
| Wave | A | 46.12 µW | +2.30% |
| Wave | B | 19.69 µW | −1.97% |

For these four readings the direct work and finer box integral agree
with the solver to within four parts per billion of the apparent heat.
Under illumination, dropping the incoming wave from the work calculation
changes the two readings to −1.30 and −0.182 µW.

Adding the three isolated radiated powers overestimates total radiation
by 1.22% under voltage drive and underestimates scattering by 43.1%
under illumination. For reception the incident wave's work supplies
the scattered power and the heat.

## What agreement can hide

Replace B by air while retaining its interface. The boundary still
reports 3.19 fW of heat. That equals its scattered power, as predicted by
the [leakage calculation](../../joint/power/README.md) for a transparent
boundary. Preserving this signed residual helps distinguish mesh error
from material loss.

All these comparisons use the same approximate currents. They test
energy accounting. A claim about physical accuracy would also need
mesh refinement and a separate solution for the currents.

## Reproduce

The first command checks the saved numbers with the Python standard
library. The remaining commands require a source checkout with PyTorch,
NumPy and a C++17 compiler. The [tests](../../../tests/joint/test_energy.py)
also compare forward and reverse derivatives of each heat with centered
differences in both x positions, real permittivities and losses.

~~~sh
python -S -m experiments.assembly.energy.check
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python -m experiments.assembly.energy.study > /tmp/energy.csv
python -S -m experiments.assembly.energy.check /tmp/energy.csv
python -m unittest tests.joint.test_energy
~~~
