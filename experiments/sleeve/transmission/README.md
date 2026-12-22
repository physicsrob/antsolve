# What can drive a static jacket?

Using the electric current of a dielectric boundary as a source of
Coulomb fields would make **a wall filled with air** polarize the
jacket. This error survives refinement.

## A transparent sphere

The [PMCHWT boundary solve](../../../antsolve/solvers/joint/solid.py) uses
$J=\mathbf n\times H$ and $M=-\mathbf n\times E$ with outward normal
$\mathbf n$. Both equivalent currents persist in air. With $e^{j\omega t}$,
the charge inferred from $J$ alone is
$-\nabla_s\cdot J/(j\omega)=\mathbf n\cdot D$.

Consider a sphere of radius $a$ and relative permittivity $\epsilon$
in a uniform field $E_0$ along $x$. Matching potential and normal
displacement gives the static interior field $3E_0/(\epsilon+2)$.
The inferred charge differs from the physical bound charge
$\mathbf n\cdot P$ by $\epsilon_0\mathbf n\cdot E_{\rm in}$.
On the positive $x$ axis at $r>a$, the two predictions are

$$
\frac{E_{x,J}}{E_0}=\frac{2\epsilon}{\epsilon+2}\left(\frac ar\right)^3,
\qquad
\frac{E_{x,\rm sc}}{E_0}=\frac{2(\epsilon-1)}{\epsilon+2}\left(\frac ar\right)^3.
$$

At $r=2a$ in air the first gives $1/12$ and the second gives zero.
The static curl field of $M$ cancels the excess.

[Reproduce the comparison](sphere.py) with a 1 V/m plane wave
travelling along $+z$, $a=0.1$ m and $ka=0.01$. Each row uses one
pair of solved currents on an equal-volume polyhedron. The first two
columns of fields use $1/(4\pi R)$ and its gradient. The last uses the
[outgoing field](../../../antsolve/solvers/joint/fields.py). Entries are
magnitudes of scattered $E_x$ in V/m, excluding the incident wave.

| $\epsilon$ | Mesh level | Coulomb from $J$ | Static with $M$ | Full wave |
|---:|---:|---:|---:|---:|
| 1 | 1 | 0.08300 | 2.18e−6 | 1.91e−7 |
| 1 | 4 | 0.08333 | 8.40e−7 | 5.90e−9 |
| 4 | 1 | 0.16600 | 0.12450 | 0.12453 |
| 4 | 4 | 0.16664 | 0.12498 | 0.12500 |

The script checks complex amplitudes against the static formulas within
0.001 and 0.0001 V/m at levels 1 and 4. Both fields that include $M$
must be below 0.000005 V/m in air. These tolerances apply to this case.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m experiments.sleeve.transmission.sphere
~~~

## Illumination and power

A second omission matters in reception. In the transverse static limit
the potential outside a bare perfectly conducting cylinder is
$-E_0(r-a^2/r)\cos\phi$. Give the annulus $a<r<b$ relative
permittivity $1-j\delta$. At $\delta=0$ the derivative of jacket heat
per unit length with respect to $\delta$ is $\omega\epsilon_0/2$ times
the integral of $|E|^2$ over the annulus. The incident and scattered
fields have zero angularly averaged cross term. Their integrals are
$\pi|E_0|^2(b^2-a^2)$ and $\pi|E_0|^2(a^2-a^4/b^2)$ respectively.
Driving the jacket only by the metal charge captures the fraction
$a^2/(a^2+b^2)$ of this heat slope, just $4/13$ for $b=1.5a$.

In transmission the [static control](../static.py) has no separate outgoing field.
Global power balance alone cannot validate local flux around one
conductor when the correction couples several. For example, a lossless
correction $\Delta Z$ equal to $j\alpha$ times a two-by-two matrix of
ones acts on peak currents $I=(1,j)$. For real $\alpha$, the work
$\Re[I_i^*(\Delta Z I)_i]/2$ is $-\alpha/2$ on one conductor and
$+\alpha/2$ on the other. Total work and both heats vanish. The
exterior field from the metal currents alone omits this exchange.

The [routed model](../README.md) feeds the leading polarization currents
into the same exterior operator as the wire. Coupling to a wall uses
both equivalent surface currents. Their electric and magnetic fields
can cancel even when each is large. This fixes the mechanism above
for the moments retained in the projection. A global power sum still
cannot certify the near field of a single jacket. Plane-wave illumination
of a jacket is outside the current interface.
