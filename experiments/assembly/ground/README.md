# Electric surface currents above ground

Two independent calculations test the field reflected back onto
[prescribed electric currents](protocol.md) on a flat and a tilted
panel. The complex reaction $Z^r_{ij}$ is minus the field from current
$j$ tested against current $i$, per ampere squared. Its units are ohms.
The slope moves both panels straight up, with their shape and current
held fixed. The test concerns entries of the operator before solving.

**Use the existing adaptive surface interaction for the weighted
mirror. Integrate only the remaining reflected field separately.**
On the square at 3 mm this reduced the height slope error over
seawater from 2.68% to 0.00106% with the same residual quadrature.

## Registered comparison at 300 MHz

Both panels have 12 mm minimum clearance. All [frozen checks](protocol.md)
passed. The table gives relative differences between calculations.
The reaction and slope columns give the worst
complex entry. The balance column covers every complex mixture of
currents. The last column singles out the weakest work eigenmode.

| Lower medium | Reaction | Slope | Power balance | Weakest mode |
| --- | ---: | ---: | ---: | ---: |
| Air | 0 | 0 | 8.74e−14 | 8.68e−14 |
| Perfect conductor | 3.13e−9 | 1.65e−8 | 3.08e−12 | 2.16e−12 |
| Soil | 3.06e−9 | 9.81e−9 | 1.92e−9 | 1.46e−9 |
| Seawater | 3.10e−9 | 9.87e−9 | 2.23e−9 | 1.15e−9 |

The largest changes on refinement were 1.50e−5 in reaction and
3.86e−5 in slope. At unit peak current norm the smallest accepted work
was 86.4 µW, above the 1 µW floor.

With 1 A on the flat panel alone over seawater, 0.277 mW reaches the sky
and 87.82 mW crosses the interface. Of that transmission, **86.62 mW**
comes from waves evanescent in air. Omitting that part can miss 98.5%
of accepted work over seawater and 93.1% over soil. Dropping the flux
cross terms gives worst discrepancies of 147% and 309% respectively.

On the separate 3 mm [low wire](../../physics/lowwire/README.md)
over seawater, the prescribed first axial mode gives 44.01 W of work,
40.46 W entering the ground from the evanescent spectrum. The angular
and Cartesian results agree within 8.9e−9 in reflected reaction,
6.1e−8 in height slope and 1.1e−8 in each power component.

These tests cover fixed electric currents above a flat, homogeneous
half-space. A driven antenna, induced magnetic currents on a solid,
angular redistribution on a round tube, ground contact and burial
remain open. The installed surface solver still uses free space.

## What changes near the plane

In a separate exploratory test, lower the flat 15 mm square from 12
to 6 to 3 mm. Against a perfect plane at 3 mm, using six Gauss points
per triangle coordinate on the point dyad misses the height slope by
0.0993%. The same quadrature on the weak form misses by 0.0221%.
The [existing adaptive mutual kernel](../../../antsolve/solvers/joint/coupling.py)
with an explicit mirror at order 6 misses by **0.0000086%**.
[The controls](clearance.csv) include weak quadrature at orders 14 and
18 and adaptive integration at order 10. The factor of two in the
[adaptive slope](clearance.py) accounts for the image moving down when
the panel moves up.

Repeat at 3 mm over both lossy media. Change only the image part of the
point dyad. With $\gamma=(\epsilon-1)/(\epsilon+1)$, add
$\gamma(Z_{\rm adaptive}-Z_{\rm point})$ for the
perfect-plane pair and apply the same correction to the derivative.
The table gives the larger relative error across soil and seawater as
a percentage.

| Points per triangle axis | Image integration | Reflected reaction | Height slope |
| ---: | --- | ---: | ---: |
| 4 | Fixed | 0.430% | 2.682% |
| 4 | Adaptive | 0.000279% | 0.00106% |
| 6 | Fixed | 0.0126% | 0.0992% |
| 6 | Adaptive | 0.0000110% | 0.0000639% |

[This reference](lossy.py) integrates the exact transform of the square
over the full angular spectrum. For phase $a x+b y$ in unit square
coordinates write $M_n(t)=\int_0^1 s^n\exp(ts)\,ds$. The normalized
$x$ component of the transform is
$[2 M_1(a+b)-M_0(a+b)+M_0(a)-(1+\exp b)M_1(a)]/b$.
Swap $a,b$ and negate for $y$. Midpoint azimuths avoid zero denominators.
The [last reference change](lossy.csv) was below $7.1\times10^{-12}$
relative for both reaction and slope.

## Independent calculations

[Spatial](panels.py) samples both triangles supporting each edge
function. It projects the currents onto the radial, azimuthal and
vertical axes of each source and receiver pair and contracts the
[reflected point dyad](../../physics/earth/derivation.md). At zero
horizontal separation the two horizontal components coincide and
the vertical cross term vanishes. The dyad splits off a perfect image
weighted by $\gamma$ for lossy earth.
Differentiate the kernel in $a=k(z+z')$ and multiply by $2k$.

Two controls use the weak free-space operator, with the scalar Green
function tested against $f_i\cdot f_j-\mathrm{div} f_i\,\mathrm{div} f_j/k^2$.
Use the smooth real part of $jk\eta G$ on the physical panels to compute $R^0$.
For a perfect conductor use the complete interaction with the explicit
mirror, transporting each current as $(-J_x,-J_y,J_z)$ and reversing
its divergence. In either case the signed triangle fluxes cancel on
the shared edge and vanish on the outside edges.

[Angular](spectrum.py) instead integrates the current transforms. Use the
[previous TE and TM conventions](../../physics/earth/derivation.md).
For horizontal unit direction $d=(\cos\phi,\sin\phi,0)$, put
$u=\sqrt{1-\mu^2}$, $s=\hat z\times d$ and $p^\pm=\pm\mu d-u\hat z$.
Project $\int f \exp[jk(ud\cdot r\pm\mu z)]\,dS$ onto $s,p^\pm$
to obtain $B^\pm$. Integrate the inner triangle coordinate exactly
using the first two exponential moments. Use Gauss points along the
other coordinate. The receiver transform $A$ equals $B^-$ at opposite
azimuth with the TE component negated. Conjugating the upward transform
would give the wrong height dependence on the evanescent spectrum.

With $D=\mathrm{diag}(r_s,r_p)$, average over azimuth and integrate
$A^T D B^-$ over $0<\mu<1$ and $\mu=-jx$ with measure $j\,dx$,
$x>0$. Multiply by $\eta k^2/(4\pi)$. Displacement $h$ adds
$\exp(-2jk\mu h)$ inside this integral. Compare centered differences
at 2 and 1 µm with the spatial derivative.

## Power for every drive

For any peak edge-current vector $c$, accepted work is
$\tfrac12\mathrm{Re}\,c^H(R^0+Z^r)c$. Separately integrate
$\|(B^+ + D B^-)c\|^2$ over propagating waves for the sky.
For the lower half-space, use $v=\sqrt{\epsilon-u^2}$ with outgoing
or decaying roots and weight the squared TE and TM components of
$B^-c$ by the respective transmitted-field admittances

$$
\frac{\mathrm{Re}\,v}{|\mu|}\left|\frac{2\mu}{\mu+v}\right|^2,
\qquad
|\mu|\,\mathrm{Re}(\epsilon/v)
\left|\frac{2v}{\epsilon\mu+v}\right|^2.
$$

Average over azimuth, integrate in $d\mu$ or $dx$, and multiply
by $\eta k^2/(16\pi)$. These fluxes use the same transforms as the
angular reaction. The work side uses the distinct spatial calculation.
[Replay](replay.py) diagonalizes the work form, normalizes the power
difference by the floored work eigenvalues and takes its spectral radius.
This bounds the relative discrepancy for every complex drive, including
the least-work mode. The [protocol](protocol.md) sets the floors and
tests before the comparison.

## Reproduce

Run from the repository root. Both replays use only Python's standard
library. Live tests and [regeneration](study.py) require NumPy and SciPy.
Regenerate the clearance CSV before the lossy one. The clearance
experiment also uses Torch and the C++17 surface kernel.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m experiments.assembly.ground.replay
python -m experiments.assembly.ground.lossy
python -m unittest experiments.assembly.ground.test_ground
python -m experiments.assembly.ground.study --write
python -m experiments.assembly.ground.clearance --write
python -m experiments.assembly.ground.lossy --write
```

In [evidence.csv](evidence.csv) each row is a complex matrix in panel
order or a single wire value. `free` is $R^0$ and `reflected` is $Z^r$
in ohms. `slope` and `coarse_slope` use Ω/m. `sky`, `prop` and `evan`
are power forms in W/A². The horizontal-wire control uses a single
fixed axial mode uniform around the tube. Its independent Cartesian
calculation reuses the [low-wire integration](../../physics/lowwire/method.md)
for reaction and evanescent transmission, plus that study's separate
polar integral for propagating power.

| Method | Base | Intermediate | Final |
| --- | --- | --- | --- |
| Weak mirror, points per triangle coordinate | 8 | | 10 |
| Point dyad, triangle order / spectral order / tail | 4 / 10 / 22 | 4 / 14 / 32 | 6 / 14 / 32 |
| Panel transform, spectral order / tail / outer order | 10 / 22 / 16 | 16 / 32 / 16 | 16 / 32 / 28 |
| Wire transform, spectral order / tail | 8 / 16 | | 12 / 24 |
| Wire Cartesian, spectral order / axial cutoff | 10 / 512 | | 14 / 1024 |

Tail lengths are in units of exponential attenuation from the minimum
clearance. The angular grid also refines the number of azimuths with
horizontal wave number. Point integration uses the existing research
subtractions and a cutoff in $u$. Angular integration cuts off in $x$
and uses the complete Fresnel factors.
