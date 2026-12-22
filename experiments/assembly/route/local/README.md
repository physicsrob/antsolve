# Does the feeder field get smaller on a finer mesh?

**The tangential electric field falls by about a third on all four
measured spans** when the wire panels shorten from 630 to 420 mm.
At a single height, 13.875 m, the hoop field on the positive leg
almost doubles. Moving a panel boundary changes where that probe
lands relative to the panel center.

These are surface RMS values in mV/m at 1 V peak drive. Within each
column the three values correspond to 1,260, 630 and 420 mm panels.

| Height (m) | Leg | Hoop | Axial | Combined | Combined drop, level 2 to 3 |
| --- | --- | ---: | ---: | ---: | ---: |
| 13.04–14.30 | +y | 104.87 / 52.24 / 34.77 | 6.11 / 4.66 / 3.91 | 105.04 / 52.45 / 34.99 | 33.29% |
| 13.04–14.30 | −y | 105.93 / 52.78 / 35.07 | 6.11 / 4.70 / 3.94 | 106.11 / 52.99 / 35.30 | 33.39% |
| 8.00–9.26 | +y | 70.25 / 35.16 / 23.20 | 5.79 / 3.78 / 2.95 | 70.49 / 35.36 / 23.39 | 33.86% |
| 8.00–9.26 | −y | 70.72 / 35.30 / 23.44 | 5.91 / 3.73 / 2.95 | 70.97 / 35.49 / 23.63 | 33.44% |

## Why the probes disagree

The dominant hoop residual varies almost linearly with signed distance
from the panel midpoint. Multiplying that distance by a single cosine
around the wire accounts for **99.1–99.8% of the hoop mean square**
across the twelve cases. At 13.875 m the finest mesh puts a boundary
5 mm above the probe, moving it from 110 mm below one panel midpoint
to 205 mm above another.

| Height on +y | Level | Position in panel, from below | Nearest cut (mm) | Offset from center (mm) | Hoop RMS (mV/m) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 13.875 m | 1 | 66.27% | 425 | +205 | 59.45 |
| 13.875 m | 2 | 32.54% | 205 | −110 | 31.76 |
| 13.875 m | 3 | 98.81% | 5 | +205 | 58.35 |
| 8.125 m | 1 | 9.92% | 125 | −505 | 97.76 |
| 8.125 m | 2 | 19.84% | 125 | −190 | 35.23 |
| 8.125 m | 3 | 29.76% | 125 | −85 | 15.58 |

On level 3 at 13.875 and 13.885 m, the signed cosine projections
are +58.33 and −58.09 mV/m. The field reverses across the new cut.
Moving 100 mm down to 13.775 m reverses the apparent refinement trend
as well. There the hoop RMS drops from 60.85 to 30.41 mV/m.

## What remains unresolved

Very close to the cut the axial component grows sharply. Here are
level 3 samples on the positive leg below 13.880 m.

| Distance from cut | Hoop RMS (mV/m) | Axial RMS (mV/m) |
| ---: | ---: | ---: |
| 5 mm | 58.35 | 0.54 |
| 0.401 mm | 31.43 | 41.44 |
| 0.0115 mm | 2.76 | 176.79 |

At the closest sample the axial field changes by 3.21 mV/m when
halving the exterior approach distances. For the **axial component
alone**, increasing the sampling from 28 to 60 stations changes the
span RMS by up to 26.3% of the latter value. Its convergence remains
open. The combined RMS is dominated by the broad hoop residual.
Across all spans and levels, its largest changes are 0.72% for that
station refinement, 0.032% for doubling the angular samples on the
coarse axial rule, and 0.10% for halving the approach distances.
These are sensitivity checks. They give no bound on peak field or on
the error in impedance, radiation, or fields elsewhere.

## What the test measures

Away from the feed on a perfect conductor, both tangential components
of the electric field must vanish. The [experiment](study.py) keeps the
1 V source, 7.1 MHz frequency, 50 mm surface gap to the floating support,
and the support mesh fixed. It uses the [site meshes](../../site.py)
and [doublet geometry](../../../../examples/feeder_clearance.py).
The two 1 mm radius legs lie at $y=\pm25$ mm. Each measured span is
1.26 m long, covering one, two and three complete panels on levels
1, 2 and 3 respectively. All keep angular order 2.

Sample from air, moving radially toward the metal. Extrapolate each
complex field component before computing its magnitude. A quadratic
through heights $4h,2h,h$ has the boundary value

$$
T_h = [E(4h)-6E(2h)+8E(h)]/3.
$$

Use $h=2.5$ µm. Recalculate at 5 µm to check the approach. For a
component $T$ the surface RMS is

$$
R^2=\frac{1}{L}\int_{z_0}^{z_0+L}
\frac{1}{2\pi}\int_0^{2\pi}|T(z,\phi)|^2\,d\phi\,dz.
$$

The radius is constant so this gives equal weight per unit area.
The combined tangential RMS is $\sqrt{R_z^2+R_\phi^2}$.

## Panel position

Let $d(z)$ be the signed height above the midpoint of the containing
panel. The angular coordinate runs from $+x$ toward $+y$ and the
positive azimuthal unit vector is $(-\sin\phi,\cos\phi,0)$.
The two legs are separated along $y$, so a field along that axis
appears in the hoop component as a cosine. Fit

$$
T_\phi(z,\phi)\approx b\,d(z)\sqrt{2}\cos\phi.
$$

The [saved rings](rings.csv) include the complex coefficient
$C(z)=\langle T_\phi\sqrt{2}\cos\phi\rangle_\phi$. Use the
least-squares slope $b=\langle d C\rangle_z/\langle d^2\rangle_z$
and report the fraction $|b|^2\langle d^2\rangle_z/R_\phi^2$
of the squared field represented by the fit. For a panel of length
$\ell$, $\langle d^2\rangle_z=\ell^2/12$. The signed probe values
project $C$ onto the phase of $b$. This diagnostic retains the phase
reversal that an RMS magnitude loses. The PEC test itself uses the
entire field without subtracting the fit.

The [tube current basis](../../../../antsolve/solvers/joint/round.py)
allows a hoop current proportional to $\cos\phi$ on one straight panel,
constant along its length, with zero axial current. Testing against that
current asks for the panel mean of $C$ to vanish. A linear variation about
the midpoint has zero mean for every slope. Such a residual can be large
at the ends even when the panel mean is tiny. At 60 stations the RMS of
the individual panel means is below 0.005 mV/m in all twelve cases.
The corresponding estimate at 28 stations is below 0.060 mV/m.

## Independent controls

* **Axial sampling.** Split both spans at the union of all panel seams,
  at distances 0, 420, 630, 840 and 1,260 mm from the lower end of each
  span. Use the same [open rule](rule.py) for every current mesh.
  A cubic map $u=1/2+3t/4-t^3/4$ moves the Gauss–Kronrod 7 and 15 nodes
  toward both ends of each interval. Include its Jacobian in the weights.
  A subset of three nodes per interval also integrates cubics exactly in
  physical height. These rules give 12, 28 and 60 stations per span.
  The closest station to an internal cut is 0.401 mm away on the
  28-station rule and 11.5 µm away on the 60-station rule.
* **Azimuth.** Use six equally spaced angles at every station.
  Repeat with twelve angles at the same 12 coarse axial stations,
  holding the approach to the surface fixed.
* **Exterior approach.** Compare $T_h$ and $T_{2h}$ at every station
  and angle of the finest rule. Take the RMS of their complex difference
  and divide by the RMS of $T_h$. This retains changes in phase.
* **Original probes.** Evaluate independently at twelve angles on the
  positive leg. Cross-check the 8.125 and 13.875 m hoop amplitudes against
  the [archived site traces](../../predictions/). The level 1 archive
  has only a linear extrapolation, so compare within its reported change.
  For levels 2 and 3 use the quadratic extrapolation to one part per million.

## Reproduce

From the repository root, replay the recorded field integrals with only
the Python standard library.

```sh
python -S -m experiments.assembly.route.local.assess
```

To recompute the three loaded solutions and all field samples with
the numerical dependencies installed, use a private operator cache.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m experiments.assembly.route.local.study /tmp/rings.csv --cache /tmp/operators
python -S -m experiments.assembly.route.local.assess /tmp/rings.csv
```
