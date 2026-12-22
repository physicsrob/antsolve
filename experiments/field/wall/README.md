# A dielectric wall beside a balanced line

**Put more x cuts near the wires.** Keeping the same 1,080 unknowns,
redistributing six x intervals cut the error in the derivative of
reaction with respect to relative permittivity from 2.34% to 0.82%.
The error in the motion slope fell from 5.22% to 1.84%. These results
use a prescribed incident wave. They isolate the wall from uncertainty
in the antenna currents, turns and drive.

The wall spans 1.20 × 0.15 × 2.40 m. Its center is at $(0,0.301,2.5)$ m.
For 2 mm diameter wires, the gap to the nearer wire is 200 mm.
At 7.1 MHz the table compares each mesh with an exact weak-contrast
reference. The first percentage divides the spurious reaction of the
air-filled box by the true material slope. The last three columns give
relative errors in that slope, its y derivative and the heat slope.

| Intervals | Spacing | Air / slope | Material | Motion | Heat |
|---|---|---:|---:|---:|---:|
| 4 × 1 × 8 | Uniform | 38.91% | 7.90% | 15.30% | 7.95% |
| 6 × 1 × 8 | Uniform | 8.90% | 2.48% | 5.70% | 2.48% |
| 8 × 1 × 8 | Uniform | 1.32% | 1.59% | 3.47% | 1.61% |
| 8 × 1 × 8 | Centered x | 0.218% | 0.45% | 1.08% | 0.45% |
| 6 × 1 × 12 | Uniform | 8.57% | 2.34% | 5.22% | 2.33% |
| 6 × 1 × 12 | Centered x | 0.068% | 0.82% | 1.84% | 0.81% |
| 6 × 1 × 12 | Centered x, graded z | 0.124% | 0.83% | 1.90% | 0.82% |
| 6 × 2 × 12 | Uniform | 8.46% | 2.31% | 5.12% | 2.30% |
| 6 × 2 × 12 | Centered x | 0.142% | 0.84% | 1.81% | 0.83% |

Increasing self quadrature from 12 to 16 on the uniform 6 × 1 × 12 grid
moved both reaction slopes by about 0.003%. Increasing incident-field
quadrature from 10 to 14 changed the excitation by at most $3.3\times10^{-9}$
in relative norm. Eight centered x intervals and eight z intervals gave
the most accurate slopes with 960 unknowns, even though six centered x
intervals and twelve z intervals gave a smaller air residual.

## Choosing the cuts

~~~python
from antsolve.solvers.joint import box

wall = box((0, 0.301, 2.5), (1.20, 0.15, 2.40), (8, 1, 16))
~~~

The arguments are center, full side lengths in metres, and interval
counts in x, y, z order. Each face has alternating diagonals.
Even x and z counts preserve both mirror symmetries on the broad faces.
A second y interval adds a row of triangles on the narrow faces only.

The boundary carries $N=12(n_x n_y+n_y n_z+n_z n_x)$ electric and
magnetic unknowns together. A single complex double matrix takes
$16N^2$ bytes before any metal, factorization or derivative storage.
The 8 × 1 × 16 grid has 150 mm cells in every direction and uses
50.8 MiB for one matrix. With two thickness intervals, the smallest
angle goes from 45° to 26.6° and the matrix grows to 68.1 MiB.

The wavelength in air is 42 m, but the nearest wire axis is only
$d=201$ mm away. For a quick [spacing comparison](control.py), average
the incident field across each x column of the front face. The RMS
difference from those averages is 40.9% of incident RMS with six equal
cuts. The centered rule $x=d\sinh(t\,\mathrm{asinh}(0.6/d))$ on
$t\in[-1,1]$ lowers it to 31.2%. This measures variation within a column.
The installed constructor uses uniform spacing. In this study, moving
vertices along the same boundary leaves connectivity fixed. Eight
centered x intervals run from 94 to 234 mm. With eight z intervals the
smallest angle is 17.4°. Sixteen z intervals bring it up to 32.2°.

[Field singularities at sharp edges](https://doi.org/10.1051/m2an:1999155)
motivate a second [spacing test](edge.py). For a local 90° dielectric
wedge, continuity of potential and normal displacement around the edge
gives the leading contrast mode $r^\lambda f(\theta)$ with
$2\cos(\pi\lambda/2)=(\epsilon_r-1)/(\epsilon_r+1)$. Here
$\lambda=0.80582+0.00533j$. Energy per unit length within radius $r$
scales as $r^{2\mathrm{Re}\lambda}$. Shrinking the first interval like
$n_z^{-1/\mathrm{Re}\lambda}$ gives a local contribution scaling as
$n_z^{-2}$. The 12 z intervals range from 130 mm at the ends to 243 mm
in the middle. This local model cannot determine a corner amplitude.

## An exact weak-contrast check

Prescribe a TEM wave on a pair of infinite line sources. Their axes
are at $x=0$, $y=\pm25$ mm. Write $u=y-0.025$, $v=y+0.025$ in metres.
Use peak phasors with time dependence $e^{j\omega t}$. Hold $C$ fixed
to give 1 V/m at the original near-face center.

$$
\mathbf E=C e^{-jk(z-2.5)}
\left[\frac{(x,u,0)}{x^2+u^2}-\frac{(x,v,0)}{x^2+v^2}\right],
\quad \eta\mathbf H=\hat{\mathbf z}\times\mathbf E .
$$

For the tested fields $b=(E,\eta H)$ solve $Aq=b$ for $q=(J,M/\eta)$.
At $\epsilon_r=1$ the bilinear reaction $R=-b^T Gq$ should vanish,
where $G=\mathrm{diag}(I,-I)$. Keep the residual. With $A_\epsilon$
the interior material derivative and $q_y=A^{-1}b_y$ for rigid
translation in positive y, evaluate $S=q^T G A_\epsilon q$ and
$T=2q_y^T G A_\epsilon q$. Units are VA and VA/m for this incident field.

The [reciprocity integral](https://real.mtak.hu/85341/1/Efficient_Perturbation_Method_for_Computing_Two_Port_Parameter_Changes_u.pdf#page=2)
gives independent references for the reaction slopes. Absorbed power
$P$ at $\epsilon_r=1-j\tau$ uses the squared magnitude.

$$
S=-\frac{jk}{\eta}\int_D\mathbf E\cdot\mathbf E\,dV,\quad
T=\partial_{y_c}S,\quad
\left.\frac{dP}{d\tau}\right|_0=\frac{k}{2\eta}\int_D|\mathbf E|^2\,dV.
$$

Integrate x analytically using
$|\mathbf E|^2=(0.05 C)^2/[(x^2+u^2)(x^2+v^2)]$. The z integral gives
$\sin(kH)/k$ for the bilinear form and height $H$ for heat. Simpson
quadrature finishes y. Its translation derivative is the far-face value
minus the near-face value. The [replay](check.py) separately integrates
both Cartesian components in x and y. At 7.1 MHz the references are
$-j\,22.56025$ µVA, $j\,253.95430$ µVA/m and 11.52351 µW per unit loss.

## Heat at finite contrast

For $\epsilon_r=4-0.2j$ the exterior air operator $D_0$ gives heat
as $\tfrac12\mathrm{Re}(q^H b-q^H D_0q)$. Separately, the
[interior potentials](../../physics/boundary/body.py) reconstruct the
total field for integrating $0.2 k |\mathbf E|^2/(2\eta)$ throughout
the wall. The volume rules use 6 × 5 × 10 and 10 × 8 × 16 Gauss points
on each half of the wall split at $x=0$. Both heat calculations use
the same solved currents.

| Intervals | Spacing | Work, nW | Coarse volume, nW | Fine volume, nW |
|---|---|---:|---:|---:|
| 4 × 1 × 8 | Uniform | 465.98 | 443.96 | 444.58 |
| 6 × 1 × 12 | Uniform | 495.64 | 482.52 | 485.14 |
| 6 × 1 × 12 | Centered x | 502.55 | 491.74 | 494.57 |
| 6 × 2 × 12 | Centered x | 503.30 | 492.70 | 496.04 |
| 8 × 1 × 8 | Centered x | 505.01 | 503.39 | 507.49 |

The final pair of estimates differs by 0.49%, while changing the
volume rule moves its own estimate by 0.81%.

To isolate sampling error, [extrude each near-face triangle](prisms.py)
through the wall. On the final mesh, switching between 7 and 12 points
per triangle moved the volume estimate by at most 0.047%. Switching
between 4 and 8 Gauss points through the thickness moved it by at most
0.035%. The 12 × 8 rule gives 502.52 nW, 0.49% **below** work. The fine
Cartesian rule had landed 0.49% **above** work. Testing the two axes
separately matters because their errors can cancel.

Volume and boundary calculations agree to about half a percent on
one mesh. Shared currents leave the error
in the currents themselves unmeasured at finite contrast.

## The magnetic block at low frequency

On 4 × 1 × 8 cuts the estimated 1-norm condition number of the air
operator grows from $5.35\times10^4$ at 7.1 MHz to $6.30\times10^8$
at 71 kHz. The relative residual stays below $5\times10^{-12}$.
[Conditioning and cancellation](https://doi.org/10.1109/TAP.2017.2738061)
are separate concerns.

Test the operator before solving. Map each linear vertex hat $\phi$
to the divergence-free current $\mathbf n\times\nabla_S\phi$ via the
edge incidence matrix $V$. The [curl identity](../low/README.md#why-the-exact-static-term-vanishes)
requires the magnetic block $V^T K V$ to decay as $O(k^2)$. The
electric block $V^T L V$ starts at $O(k)$. These [Frobenius norms](loops.py)
in ohms include both air contributions to the transmission operator.

| Frequency | Electric, order 16 | Magnetic, order 8 | Magnetic, order 16 | Air / slope, orders 8 and 16 |
|---|---:|---:|---:|---:|
| 7.1 MHz | 170.64 | 0.755 | 0.296 | 38.93%, 38.91% |
| 710 kHz | 17.06 | 0.903 | 0.0561 | 39.12%, 38.94% |
| 71 kHz | 1.706 | 0.905 | 0.0581 | 1.58%, 39.01% |

The magnetic norm stops falling. At 71 kHz the small air residual at
order 8 hides a [wrong sign for the material slope](../low/README.md).
At 7.1 MHz both orders agree on a substantial mesh error.

## Reproduce

The [mesh estimates](control.py) and the [comparison](check.py) use
only the Python standard library. The comparison reads the
[wall observations](measurements.json), [magnetic blocks](loops.json)
and [prism integrals](prisms.json).
Run from a source checkout.

~~~sh
python -m experiments.field.wall.control
python -m experiments.field.wall.edge
python -m experiments.field.wall.check
~~~

For new measurements use NumPy, SciPy, PyTorch and a C++17 compiler.
Passing case names limits the [study](study.py) to those cases.
Without names it runs all meshes.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m unittest tests.joint.test_wall tests.joint.test_solid.SolidGeometry
python -m experiments.field.wall.study base mid center
python -m experiments.field.wall.loops
python -m experiments.field.wall.prisms
~~~
