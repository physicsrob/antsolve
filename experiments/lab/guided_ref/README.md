# Where the return current flows on a coated line

The differential bound mode on two identical metal wires carries **unequal
axial currents when the jackets differ**. With relative permittivities
2.3 and 4, the second core carries −1.10332 A per ampere on the first.
The remaining +0.10332 A flows as displacement current, almost all in
air. This result belongs to one mode of an infinite line. A finite feed
and its terminations determine how strongly each mode is excited.

The [protocol](protocol.md) in `d6e033c` specifies both circular jackets,
the signs and the comparison targets. At $k_0D=0.15$, these are the
[full-wave predictions](results.csv) frozen in `80fba35` before exchange.

| Jackets | Mode | $p=\beta/k_0$ | $I_2/I_1$ |
|---|---|---:|---:|
| Equal | Differential | 1.11551683 | −1 |
| Equal | Common | 1.02310748 | +1 |
| Unequal | Differential | 1.14008860 | −1.10331634 |
| Unequal | Common | 1.02703434 | +0.72479398 |
| Lossy | Differential | 1.14015334 − 0.00233347j | −1.10343646 + 0.00025757j |

“Differential” and “common” identify continuations of the two current
parities. On the lossless unequal differential branch,
$|(I_1+I_2)/(I_1-I_2)|=4.91\%$. The two opposite currents each refer
to the same positive axial direction.

## Where does the extra current go?

After freezing the modes, we [integrated the currents](ampere.py) on a
separate spatial grid. Apply the axial component of Ampère's law over
the full cross section. The boundary integral vanishes as the bound
field decays at infinity, so

$$
I_1+I_2+j\omega\epsilon_0\int e E_z\,dA=0.
$$

Here $e$ is the relative permittivity, including the loss term for the
complex case. The [spatial integrals](ampere.csv) give the following
currents per ampere on core 1.

| Lossless unequal pair | Two cores combined | Air | Jacket 1 | Jacket 2 |
|---|---:|---:|---:|---:|
| Differential | −0.10331634 | +0.10290840 | −0.00020619 | +0.00061414 |
| Common | +1.72479398 | −1.72409724 | −0.00025670 | −0.00044004 |

The largest imbalance divided by $|I_1|+|I_2|$ over all five cases fell
from 4.10e−6 to 1.16e−8 to 4.14e−12 as the quadrature increased from
16 to 24 to 32 points per axis and the exterior radius increased from
14 to 20 to 28 field decay lengths.

## Independent field solution

[Collocation](collocation.py) uses the method of fundamental solutions
with direct point-to-point distances throughout. Put $h=\eta_0 H$,
$\delta=e-p^2$ and $R v=\hat z\times v$. For axial dependence
$\exp(-j\beta z)$ both longitudinal components solve
$(\nabla_t^2+k_0^2\delta)u=0$ within each material. Eliminating the
transverse fields from Maxwell's curl equations gives

$$
E_t=\frac{-j}{k_0\delta}(p\nabla_t E_z-R\nabla_t h_z),\qquad
h_t=\frac{-j}{k_0\delta}(p\nabla_t h_z+eR\nabla_t E_z).
$$

* In air use sources at radius $s b$ inside each jacket with kernel
  $K_0(k_0\sqrt{p^2-1}\,r)$, choosing positive real decay. Each annulus
  has its own sources at radii $s a$ and $b/s$ with kernel
  $Y_0(k_0\sqrt{\delta}\,r)$. Here $r$ is the distance to a source.
  Mirror images make $E_z$ even and $h_z$ odd across $y=0$.
* Match the four tangential components at each jacket and enforce
  $E_\theta=0$ on each core. Allow a uniform impressed $E_z$ on each
  metal surface while prescribing two independent axial currents
  $I_i=\oint H_\theta\,dl$. This gives a two-by-two matrix mapping
  scaled currents to impressed fields.
* Find where the determinant vanishes. The right null vector identifies
  a source-free mode. For the lossless cases we bracketed sign changes
  over $1.0005\le p\le1.48$. The lossy solve starts at the unequal
  differential root and varies both real and imaginary parts of $p$.
  Reintegrate the metal currents between collocation angles to obtain
  the reported ratio.

## Numerical resolution

Each circle has $N$ independent points per upper semicircle. With $s=0.5$
the [refinements](refinement.csv) at $N=8,14,20$ gave worst normalized
boundary discrepancies of 9.62e−3, 1.09e−6 and 1.47e−10. These checks use
$4N+7$ shifted full-circle angles, testing PEC fields, tangential jumps
and normal displacement and magnetic flux. Axial residuals are scaled
by the maximum interface axial field, transverse and normal residuals
by the maximum tangential transverse field, using $h$ throughout.

| Largest relative change across modes | $p$ | $I_2/I_1$ | Attenuation |
|---|---:|---:|---:|
| $N=14$ to 20 | 3.91e−10 | 1.82e−8 | 2.68e−9 |
| Move sources to $s=0.43$ at $N=20$ | 9.40e−14 | 4.44e−12 | 6.25e−13 |

The full driven matrices have two-norm condition numbers up to about
$10^{10}$. [Barnett and Betcke](https://arxiv.org/abs/0708.3533)
discuss source placement and conditioning for Helmholtz problems.
Use the observed changes and boundary errors as resolution evidence.
Individual source coefficients can be sensitive. The search is limited
to the specified branches and reflection symmetry.

## Does attenuation account for the heat?

[Spatial integration](power.py) uses a polar mesh in each half-plane
split at the midline. Beyond radius $D/2$ use $r=(D/2)\cosh t$ and clip
each arc to its own half-plane. The mode calculation itself has an
unbounded exterior. Only the power and current integrals use a cutoff.

The [lossy results](power.csv) normalize powers by $\eta_0|I_1|^2$ for
peak phasors. Integrating $\tfrac12\operatorname{Re}(E\times H^*)_z$
gives 0.325861 normalized axial power. Integrating
$-\tfrac12\omega\epsilon_0\operatorname{Im}(e)|E|^2$ gives 0.0000882373
and 0.000139879 per metre in the two jackets. The heat divided by twice
the axial power gives $0.000350021$ Np/m. It agrees with
$-k_0\operatorname{Im}p$ to within 7e−13 relative on the two finest
quadratures. These are consistency checks on simulated fields.

## Reproduce

The first two commands replay the committed records with the standard
library. The last two use NumPy and SciPy to recalculate the modes and
the separate current integrals. The latter read the frozen propagation
constants in this directory.

```sh
python -m experiments.lab.guided_ref.check
python -m experiments.lab.guided_ref.ampere
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m experiments.lab.guided_ref.study .build/guided_ref
python -m experiments.lab.guided_ref.ampere --output .build/guided_ref/ampere.csv
```
