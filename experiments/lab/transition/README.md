# What happens where insulation ends?

A jacket can change a wire's electrostatic energy by **4% even when
all the prescribed charge is on the bare side**. The electric field
extends into the dielectric. A model that applies insulation only to
charge directly under the jacket misses this effect.

Take a cylindrical sheet of radius $a$. Spread equal opposite charges
uniformly over adjacent intervals of length $a/2$. Slide a concentric
jacket along the sheet from the left. Use relative permittivity 2.3
and outer radius $5.873a$, as in the
[earlier insulation study](../../physics/jacket/README.md).
The two charge intervals meet at zero.

| Where the jacket ends | Lower energy | Upper energy |
| --- | ---: | ---: |
| No jacket | 0.447994 | 0.447995 |
| At the start of the charges | 0.429977 | 0.430011 |
| A quarter radius farther | 0.399164 | 0.399195 |
| At the change in sign | 0.357892 | 0.357919 |
| A quarter radius past it | 0.296356 | 0.296376 |
| At the end of the charges | 0.264625 | 0.264642 |

The [moving edge calculation](moving.csv) holds the charge and mesh
fixed. The energy intervals are rounded outwards. The bare value comes
from the ring Coulomb integral. The other rows bracket the energy by
solving for the electric potential and electric displacement separately.
The bounds cover discretization and the finite extent of the field mesh.
They assume real positive materials
and exact arithmetic. These are electrostatic predictions for prescribed
charges, with [dimensionless normalization](method.md).

## The case that gave negative energy

Shorten each charge interval to $0.05a$ and end the insulation at the
change in sign. [Clipping the uniform jacket correction](../../physics/jacket/transition.csv)
to one side gives **−0.01688**. The [physical step](controls.csv) gives
**+0.3609767 to +0.3609956**. The previous scalar Poisson result,
+0.3609341, falls just below this interval. It used a coarser potential
mesh, which gives a lower bound.

Across all six archived widths, down to $0.001a$, the widest new
interval spans 0.0076% of the energy. Every endpoint agrees with the
previous Poisson estimate within 0.021%. The independent Fourier
solutions for air and for a uniform jacket fall inside their respective
intervals.

## A correction that preserves positive energy

Start with the bare Coulomb matrix $B$. Use the same potential mesh and
charge map to compute lower bounds $L_1$ in air and $L_\epsilon$ with
the actual jacket. Apply their difference to the **whole** charge
distribution. For $1\le\epsilon_r\le\epsilon_{\max}$ the
[variational argument](method.md#keeping-the-bare-response) gives

$$
B/\epsilon_{\max} \preceq B + L_\epsilon-L_1 \preceq B.
$$

This keeps the bare result exactly at unit permittivity. Every linear
combination of the input charges satisfies the inequalities. A second
solve for displacement gives an accuracy check.

Try two finite sleeves. From $-1.5a$ to $-0.5a$ use outer radius $2a$
and permittivity 4. Continue to zero with outer radius $1.5a$ and
permittivity 2.3. Leave both ends bare. Use all triangular currents
between $-2a$ and $2a$, vanishing at the ends.

| Current basis | Smallest interval | Energy relative to air | Worst relative error bound |
| --- | ---: | ---: | ---: |
| 15 uniform | $a/4$ | 0.3864 to 1.0000 | 0.0104% |
| 13 graded toward zero | $a/2048$ | 0.5389 to 0.9993 | 0.0052% |

These are [full matrix comparisons](matrices.csv) using generalized
eigenvalues. At fixed outer boundary $32a$, refining the field mesh
reduced the uniform basis error bound from 0.087% to 0.028%. Moving
the boundary to $64a$ gave the table above. Accuracy near the step
alone would have missed that exterior error.

## The first Antsolve wire spline

The [older local correction](../../physics/jacket/energy.csv) gave
−0.96953 on the first graded current basis function of a dipole with
21 requested intervals. The [new calculation](spline.csv) uses
[Antsolve's sinusoidal coefficients](spline.py) and includes an allowance
for representing that current by cubics. Here energy is divided by
the squared charge norm, as in the older comparison.

| Insulation near the tip | Lower energy | Upper energy |
| --- | ---: | ---: |
| Air | 0.0311089 | 0.0311109 |
| Jacket continuing past the tip | 0.0184059 | 0.0184072 |
| Jacket ending flush | 0.0198126 | 0.0198140 |
| First $0.120a$ stripped | 0.0275121 | 0.0275140 |

Both uniform controls agree with their spectral counterparts. The
81-interval rim gives the same ordering. This is a local basis test,
so it says nothing quantitative about the shift in dipole resonance.

## Limits for a wire solver

The [angular calculation](angular.csv) resolves prescribed charges
proportional to $e^{im\theta}$. At equal RMS charge, changing $m$ from
0 to 1 moves the stepped energy from about 0.361 to 0.360 when each
interval is $0.05a$ long. At $2a$ it moves from 0.340 to 0.221.
Knowing the mean charge alone loses that information. The
[close pair control](../../physics/jacket/pair.csv) illustrates why
angular charge redistribution matters for feed lines.

For bends or neighbours, start with a **shared 3D potential mesh**
and include all mutual terms. Check the actual bare matrix against
the air lower bound before adding a correction. Antsolve's
[static correction](../../../antsolve/solvers/integrals/cylinder.py)
has a distance window, so the full Coulomb proof needs that check.
The [method notes](method.md#bends-and-coupled-wires) cover the
extension and open risks. Retardation, polarization currents,
material loss and the antenna feed require separate validation.
No installed solver behavior changes here.

## Reproduce

The first command replays the [comparison criteria](protocol.md) from
the archived tables using only the standard library. The focused
tests and field solves need NumPy and SciPy. The spline study also
needs the project's PyTorch installation. Run from the checkout.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -B -S -m experiments.lab.transition.check
python -m unittest experiments.lab.transition.test_transition
python -m experiments.lab.transition.study controls moving angular matrices
python -m experiments.lab.transition.spline
python -B -S -m experiments.lab.transition.check
~~~
