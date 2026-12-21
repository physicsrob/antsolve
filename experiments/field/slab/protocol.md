# How does a detached wall affect the doublet?

Freeze the observations and limits before producing either prediction.
Keep the volume and surface predictions separate until both have been
recorded. Preserve initial results on any additional refinement.

## Geometry and normalization

Use the [free-space doublet](../../bends/methods.md#geometry-and-drive)
at 7.1 MHz, with 10 m arms, a 14 m vertical feeder, 50 mm center
spacing and 1 mm radius circular open PEC wire. There is no mast or
ground. Apply **1 V peak** along $+y$ at $z=1$ m, uniformly over
the uninterrupted 40 mm straight bottom span. Use the average of the
ring-integrated axial current on that span as port current $I$.
Keep this same applied voltage for the bare and loaded calculations,
including all fields, powers and derivatives.

Use $e^{j\omega t}$, $k=6.283185308(7.1/299.8)$ rad/m and
$\eta=376.73$ Ω. Center an axis-aligned rectangular solid of size
$(1.2,0.15,2.4)$ m at $(0,0.301,2.5)$ m. Its nearer parallel face
at $y=0.226$ m is 200 mm from the wire surface. Fill the entire
box with uniform $\epsilon_r=4-0.2j$ and $\mu_r=1$. The displacement
coordinate increases **along $+y$**, away from the wire.

## Primary comparisons

Compute $\Delta Z=1/I-1/I_0$ and $\Delta F=F-F_0$ by subtracting
the same wire's bare solution. For each comparison keep the wire mesh
and drive unchanged. Use the original global coordinates for both
complex polarizations of $F=\lim_{r\to\infty}r e^{jkr}E$ along

$$
n=(2,-1,2)/3,\qquad
p=(-4,2,5)/(3\sqrt{5}),\qquad q=(1,2,0)/\sqrt{5}.
$$

Differentiate the **loaded** impedance with respect to wall translation
at the prescribed permittivity. Include all mutual feedback. For
material heating the volume prediction integrates the internal electric
field with the peak-phasor factor $1/2$.

| Observable | Relative limit | Minimum scale |
| --- | ---: | ---: |
| Complex $\Delta Z$ | 1% | 0.01 Ω |
| Complex $d\Delta Z/dy$ | 3% | 0.1 Ω/m |
| Two-component complex $\Delta F$ | 2% | 1 µV |
| Wall heating | 1% | 1 nW |

Use complex magnitudes and the Euclidean norm across the two field
components. Divide by the larger of the fine reference norm and the
stated minimum scale. Require independent final mesh or quadrature
changes below half the corresponding limit. Report unresolved
observations separately. Require absolute imbalance between accepted
work and total radiated plus dissipated power below 0.1% of accepted
work. Radiation includes interference between the wire and wall.

## Independent controls

* At **unit relative permittivity and zero loss**, differentiate in
  real relative permittivity. The Born control is
  $dZ/d\mathrm{Re}\,\epsilon_r=-(jk/\eta) I_0^{-2}
  \int_{\rm box} E_0\cdot E_0\,dV$, without conjugation. The bare
  electric field $E_0$ uses the fixed 1 V drive. Compare with a direct
  solve at small contrasts on a compact grid. This quantity is a
  derivative per unit relative permittivity. Do not multiply by
  $3-0.2j$ to estimate the full result.
* Check the loaded translation derivative using centered displacements.
  Keep each grid attached to its moving boundaries.
* For a unit plane wave incident from $n$ with polarization $p$ or $q$,
  set the impressed voltage to zero and illuminate the entire system.
  Compare the corresponding transmitted component to
  $-jk\eta I_{\rm receive}/(4\pi)$.

The [wire equation](../../assembly/wirecheck/system.py) uses the earlier
smooth tube, including its singular integrals. The wall and the coupling
are calculated separately from the installed surface solver. This
tests dielectric response and metal feedback under shared conductor
assumptions. It supplies no validation for electrical contact, ground
or a physical feed gap.
