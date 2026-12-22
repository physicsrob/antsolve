# Volume current calculation

## Exchange fields with a metal solver

[Cube](vie.py) uses SI, peak $e^{j\omega t}$, an outgoing $e^{-jkr}$ and
[wire constants](../../../antsolve/kernels/profile.py). The cube has side $L$
and $N=n^3$ cells with $h=L/n$. Its centers are relative to the body center.
For a nonmagnetic material set
$\chi=\epsilon_r-1-j\sigma\eta/k$ with real $\epsilon_r$ and conductivity
$\sigma$ in S/m, or give the complex susceptibility directly.

```python
from experiments.physics.volume.vie import Cube

cube = Cube(n=8, side=0.08, k=6.283185308 * 299.792458 / 299.8, eta=376.73)
# Supply incident E averaged over each cell at cube.points + body_center.
moments, total_E = cube.solve(incident_E, chi=1 - 0.2j)
```

All three arrays are $(N,3)$ for one field or $(N,3,R)$ for $R$ right-hand
sides. Fields are in V/m, moments in A m. The reverse reaction against
another source uses the sum of the cell-mean incident field dotted with
these moments, without conjugation or a second volume factor. For a port
reaction, apply the minus sign and current normalization in the
[design note](../../../research/physics/dielectric-volumes.md).
A full metal solve must also account for the changed metal currents.

## Singular and neighboring cells

The [Galerkin volume formulation](https://arxiv.org/pdf/1902.02196#page=4)
here uses three constant vector functions per cell. The equivalent moment is
$m=(jk/\eta)h^3\chi E$ and the cell means solve $E=E_{\rm inc}+G\chi E$.
Keeping $E$ as unknown makes vacuum cells regular. The dense matrix handles
small problems. Above six cells per side the default is GMRES with a
zero-padded FFT applying the same translation-invariant kernel. The relative
residual tolerance is $10^{-11}$ except $2\times10^{-9}$ in the static
zero-permittivity limit.

Let $d$ be the center separation in cells, $q=kh$,
$t(u)=\max(0,1-|u|)$ and $W(u)=t(u_x)t(u_y)t(u_z)$.
Averaging the dyadic over two cubes gives the exact overlap $W$.
Move both derivatives onto it in the distributional sense.

$$
 G_{ab}(d)=\int_{[-1,1]^3}
 \frac{e^{-jq|d+u|}}{4\pi |d+u|}
 \left(q^2\delta_{ab}W+\partial_a\partial_b W\right)\,du .
$$

Mixed derivatives replace two tents with their signed derivatives.
For each diagonal, $t''=\delta_{-1}-2\delta_0+\delta_{1}$ produces three
two-dimensional integrals. These derivatives already include the local
term. At $k=0$ the Laplacian gives self trace $-1$, hence $-I/3$ by
cubic symmetry. Split at the knots and use a radial Duffy map on each
subdomain touching the singular point.

The [order study](data/kernel.csv) compares orders 4–10 with 18 on self,
face, edge, vertex and separated pairs. Order 8 changes entries by at most
$1.6\times10^{-12}$ in these cases. [Tests](test_volume.py) independently
integrate a disjoint dyadic in six dimensions and sum all interactions
between children to recover their parent block. At zero relative
permittivity the [static cube](data/static.csv) approaches the normalized
polarizability $-1.638415712936517$ from
[Helsing and Perfekt, Table 1](https://arxiv.org/pdf/1203.5997#page=29)
with 0.40% error at 16³.

## Observations and loss

[Plane waves and far projections](wave.py) integrate each pulse exactly
using a sinc factor in each coordinate. Extinction is
$\frac12\mathrm{Re}\sum E_{\rm inc}^*\cdot m$. Absorption follows from
$-kh^3/(2\eta)\sum\mathrm{Im}(E^*\cdot\chi E)$ and scattering from the
outgoing angular field integrated over solid angle. Compare these with
[flux through an enclosing surface](https://arxiv.org/pdf/1406.7260#page=4)
using point-source electric and magnetic fields integrated over each cell.
The sphere rule uses Gauss nodes in $\cos\theta$ and twice as many
uniform azimuths. The exterior probe recursively splits source cells
closer than two cell widths, keeping the solved current density fixed.

## Point dipole reference

[Sphere efficiencies](sphere.py) use 20 terms of the
[Mie solution](https://web.stanford.edu/group/tfsa/TF_reports/TF-154_Frankel.pdf#page=58),
conjugating the outgoing-wave convention to $h^{(2)}$. For a source a
distance $r$ from the center, let $y=kr$, $h_\ell=h_\ell^{(2)}(y)$
and $c_\ell=jk^3(2\ell+1)/(4\pi)$. The [returned field](hertz.py)
per unit $p/\epsilon_0$ in $\mathrm{m}^{-3}$ uses the outgoing multipole
twice, once for each direction of travel.

$$
 G_{zz}=\sum_\ell c_\ell\ell(\ell+1)a_\ell (h_\ell/y)^2,\qquad
 G_{xx}=\tfrac12\sum_\ell c_\ell
 [a_\ell(h_\ell'+h_\ell/y)^2+b_\ell h_\ell^2].
$$

The imaginary parts give the rate terms in
[Arruda et al., B4–B5](https://arxiv.org/pdf/1706.04856#page=11).
For a unit current moment the load reaction per squared length is
$j\eta G/k$. At $k=10$ rad/m, $a=0.1$ m and $r=0.2$ m this reproduces the
[separate scaled multipole results](../mie/evidence.md#point-moments-at-twice-the-sphere-radius)
for both polarizations and materials to the displayed precision.
The independent Laplace limit replaces the two summands with
$\gamma_\ell(a/r)^{2\ell+1}/(4\pi r^3)$ times $(\ell+1)^2$ and
$\ell(\ell+1)/2$ respectively, where $a$ is radius and
$\gamma_\ell=\ell(\epsilon_r-1)/[\ell(\epsilon_r+1)+1]$ follows from
continuity of potential and normal electric displacement. Changing
58 terms to 62 moves the tested dynamic fields by at most
$1.3\times10^{-9}$ relative. These unscaled Bessel products are specific
to the tested range and can overflow for higher orders or smaller $ka$.

The inscribed sphere uses either cell-center occupancy or $10^3$ midpoint
samples per cut cell. For fill fraction $f$ test the scalar average
$1+f(\epsilon_r-1)$ and a tensor retaining this tangential value while
using $1/(1-f+f/\epsilon_r)$ along the radial normal.
[Farjadpour et al.](https://math.mit.edu/~stevenj/papers/FarjadpourRo06-SPIE.pdf)
motivate the interface prescription in a different discretization. Here
neither average wins on every grid.

## Material derivatives

For fixed geometry, reciprocity gives
$dR=(jk/\eta)h^3\sum E_2\cdot d\chi E_1$ for
$R=\sum E_{\rm inc,2}\cdot m_1$. Both $E_i$ are total fields.
For the point dipole, use the same excitation twice and cancel $jk/\eta$
to obtain $dG$. Differentiate the interface tensor too. Compare with the
spherical series differenced at $\epsilon_r\pm10^{-4}$.

The [graded cube](sensitivity.py) uses
$\chi=1+x/L-0.2j(1+0.6y/L)$ and a second wave arriving from
$(0.6,0,0.8)$ with polarization $(0.8,0,-0.6)$.
Its intensity $k^2\eta|R|^2/(32\pi^2)$ in W/sr introduces conjugation
only when taking the magnitude. Compare the analytic derivatives to
a dense PyTorch solve and a centered step of $10^{-4}$ along the
specified graded perturbation.
