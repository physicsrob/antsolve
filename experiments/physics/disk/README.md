# A conducting disk under a plane wave

**The open-sheet electric equation passed the [proposed disk tests](../../../research/physics/conducting-surfaces.md#decision-tests-and-difficulty).**
At 64 sides and 16 rings, the worst errors were 0.87% in normalized scattered power
and 0.90% in its radius derivative. At 128 sides and 24 rings
the errors fell to 0.29% and 0.30%. The targets were 1% and 2%.

The disk lies in the xy plane. A 1 V/m peak x-polarized wave arrives from
+z in free space with $e^{j\omega t}$ convention. Write $x=ka$ with
$k=1$ rad/m fixed and $a$ the radius in metres. We integrate both far-field
polarizations over the sphere and divide scattered power by incident
intensity times $\pi a^2$, including this normalization in $dQ/da$.

| $ka$ | Reference $Q$ | 448 NEC patches | 96 sides × 20 graded rings | Reference $dQ/da$ (1/m) | Graded $dQ/da$ (1/m) |
|---:|---:|---:|---:|---:|---:|
| 0.1 | 0.0000484584 | 0.00663542 | 0.0000482570 | 0.00194686 | 0.00193876 |
| 0.3 | 0.00421151 | 0.0590142 | 0.00419362 | 0.0583766 | 0.0581257 |
| 0.6 | 0.0851627 | 0.226802 | 0.0847758 | 0.654057 | 0.650986 |

[Anthonissen and Boersma, §§4.1 and 4.4](https://pure.tue.nl/ws/files/2315879/447139.pdf#page=56)
give this dimensionless coefficient for incidence from the other side with the
opposite time convention. Both transformations preserve total power.
[The reference](reference.py) uses equation 4.85, exact normalized
coefficients through $x^{22}$ from Table 4.1 and ordinary six-digit
coefficients through $x^{42}$ from Table 4.2. Dropping the final four terms
[changes the slope](reference.csv) by at most $5.2\times10^{-11}$ relatively.

## What went wrong with the flat patches

[Both shipped solvers](patches.csv) give a uniform 5.30884 mA/m current on
the 60-patch sheet. Every off-diagonal magnetic field points normal to the
sheet and disappears under tangential testing. Only the half jump remains.
Reversing normals reversed current and complex scattered field exactly,
leaving $Q$ unchanged and changing the extinction coefficient from +1.910
to −1.910. The existing closure warning is warranted.

For uniform current, the disk form factor is $f=2J_1(t)/t$,
$t=x\sqrt{1-\mu^2}$ with $\mu=\cos\theta$. Apart from NEC's rounded constants,

$$
Q_{\rm patch}=\frac{x^2}{4}\int_{-1}^{1}(1+\mu^2)f^2\,d\mu
\sim \tfrac23 x^2 .
$$

The 448-patch values and centered radius differences agree with this
limit within 0.33%. The physical series starts at $128x^4/(27\pi^2)$.
From $ka=0.1$ to $0.05$, $Q$ fell by factors of **3.996** for patches,
**16.106** for the reference and **16.106** for the electric equation.

## What controls accuracy

Use the [electric field integral equation](../../../research/physics/conducting-surfaces.md#proposed-surface-equation)
with [RWG edge currents](https://doi.org/10.1109/TAP.1982.1142818).
No edge current crosses the rim. [The mesh](mesh.py) grades radii as
$r_i/a=\sin(\pi i/(2m))$ for $m$ rings. [Refinement at $ka=0.6$](convergence.csv)
separates two effects.

* With 96 sides and 20 rings, grading reduced the error from 2.804% to 0.454%.
  The uniform mesh balanced extinction and radiation within $2\times10^{-13}$.
  Power balance alone misses the error in the current distribution.
* With 20 graded rings, moving from 32 to 64 to 96 sides reduced the error
  from 2.317% to 0.751% to 0.454%. As a diagnostic, replacing the inscribed
  polygon by a circle of equal area predicts deficits of 2.103%, 0.529%
  and 0.236%. This uses $bQ(x\sqrt b)$ with $b=\sin(2\pi/N)/(2\pi/N)$.
  All reported errors use the original target radius.

[The prototype](efie.py) exploits rotational symmetry. Normal incidence
excites only the sector sine and cosine modes. On the 96 × 20 mesh this
reduces 5,568 interior edge fluxes to 116 amplitudes. We divide flux by
radius and solve on the unit mesh. [Source integration](moments.cpp)
expands the phase through degree 18 for $kR\le1.2$ and uses planar
divergence to integrate each radial power and first moment along triangle
edges. PyTorch differentiates the assembled polynomial, solve and radiation
integral at fixed connectivity. The derivative applies to uniform scaling.

## Checks and scope

* [Pair checks](pairs.csv) use independent Duffy changes of variables for
  self, edge and vertex contact and direct quadrature for a small gap.
  See [Reid, Johnson and White](https://arxiv.org/abs/1312.1703) for the
  related triangle-product reductions. Order 24 agreed within
  $1.2\times10^{-9}$ including row differences that cancel the scalar term.
* On 96 × 20, doubling near quadrature order from 12 to 24 and expanding
  the near set changed both observables by less than $2\times10^{-9}$
  relatively. The maximum entrywise reciprocity defect divided by peak
  matrix magnitude fell from $8.9\times10^{-8}$ to $6.0\times10^{-10}$
  before any symmetrization.
* [Small full-space control](checks.csv) at 12 × 3 and $ka=0.6$ used
  [the unrestricted solver](../../bends/rwg.py) with physical radius perturbed
  by ±0.01%. Edge fluxes agreed within $1.2\times10^{-9}$ relative to peak,
  and the centered derivative within $2.1\times10^{-8}$. Full angular
  quadrature confirmed the two-azimuth integral. Reversing the winding
  changed complex fields by less than $10^{-14}$ relative to peak.
  For arbitrary complex modal currents the work defect was $1.2\times10^{-7}$
  before averaging reciprocal pairs and $4.8\times10^{-14}$ after.
  The reported solves use the raw matrix.

This experiment covers one flat isolated disk under normal incidence.
Separate studies test a [driven reflector](../reflector/README.md),
a [bonded wire](../bond/README.md) and [closed metal](../closed/README.md).
General shape derivatives and very small $ka$ stability remain open.
No shipped solver changed.

Run from the repository root with NumPy, SciPy, PyTorch and a C++17
compiler with OpenMP for the unrestricted control. Replace `--check`
with `--write` to regenerate the five CSVs after checks pass.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python -m experiments.physics.disk.study --check
```
