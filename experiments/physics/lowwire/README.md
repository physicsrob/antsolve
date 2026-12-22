# A solved half-meter dipole within three radii of the ground

**Prototype a direct reflected integral for low horizontal wires.** At 3 mm
over seawater, doubling the mesh twice moved Antsolve's impedance error
from 6.440% to 6.439% to 6.438%. Replacing the entire reflected matrix
with the circularly averaged Sommerfeld integral reduced the middle
error to **0.0028%**. The solver at `e805dd6` is unchanged.

## Test

Lower the [300 MHz dipole](../../solvers/default/ground-protocol.md) to
center heights $H=3$ and $1.05$ mm. It is a 0.5 m open PEC tube along
$x$ of radius $r=1$ mm. Apply 1 V peak uniformly across the middle
$0.5/21$ m of continuous metal. Use three passive homogeneous media
under the $e^{+i\omega t}$ convention. Ordinary soil and sea use
$(\epsilon_r,\sigma)=(13,0.005)$ and $(81,5)$ with $\sigma$ in S/m. The stress test
uses $\epsilon=80-5064i$. These five synthetic cases extend the protocol
as an exploratory study.

The [short wire test](../earth/README.md) prescribes a fixed current.
Here we solve for the current after every change to the reflected field.
The [reference](reference.csv) uses a Cartesian form of the
[Sommerfeld integral](../../../research/physics/sommerfeld.md) and
1,024 axial current modes. The slope is per unit change in log center
height. The last column is the share of accepted power entering the
ground through waves evanescent in air.

| Medium | $H/r$ | Feed impedance (Ω) | Height slope (Ω) | Evanescent |
|---|---:|---:|---:|---:|
| Soil | 3 | 227.440 + j230.073 | −130.08 − j111.37 | 80.9% |
| Sea | 3 | 95.823 + j137.018 | −67.81 − j95.16 | 92.4% |
| Stress | 3 | 35.815 + j49.698 | −26.97 − j38.77 | 96.3% |
| Soil | 1.05 | 657.722 + j100.953 | −485.81 + j1369.46 | 81.2% |
| Stress | 1.05 | 111.420 + j117.231 | −248.84 − j72.07 | 97.8% |

The largest change from 512 to 1,024 modes was 0.00037% in impedance
and 0.00078% in slope. A separate change in the spectral quadrature
moved those by at most 0.000008% and 0.00027%. Power balance closed
within $9\times10^{-14}$ on the refined grid. Some integrals are shared
between work and transmission. As separate checks, a perfect image
agreed with the negative two-tube mutual block within $8\times10^{-16}$
and the existing 100 mm polar solution agreed within $2\times10^{-14}$
on all nine recorded components. The live height derivative agreed with
centered differences within $1.6\times10^{-9}$ relative.

## Does the reflected field explain the difference?

Keep Antsolve's mesh, free-space matrix, voltage tests and current space.
Replace the reflected block only. The table gives percentage errors
against the global reference, in order of complex feed impedance,
the complex field pair and integrated sky power. Use 24 cuts per arm
and 6 across the drive.

| Medium | $H/r$ | Antsolve GN 2 | Direct rings |
|---|---:|---:|---:|
| Soil | 3 | 0.820 / 0.585 / 1.03 | 0.0069 / 0.0015 / 0.0030 |
| Sea | 3 | 6.44 / 5.28 / 2.76 | 0.0028 / 0.0026 / 0.0050 |
| Stress | 3 | 59.91 / 39.11 / 45.56 | 0.0053 / 0.0056 / 0.0105 |
| Soil | 1.05 | 15.19 / 2.25 / 3.00 | 0.0276 / 0.0038 / 0.0074 |
| Stress | 1.05 | 111.31 / 37.78 / 41.35 | 0.0078 / 0.0059 / 0.0117 |

Antsolve met the 1%, 1%, 2% limits only over ordinary soil at three
radii. It missed **all three limits** on each other case. Every Antsolve
middle-to-fine change was below 0.008%, well inside the refinement
limits. Mesh refinement alone would miss every failure.
Over the most conductive medium at 1.05 radii the ground power
inferred from accepted less sky power was low by 81.5% of reference
accepted power.

[All three meshes](comparison.csv) include 12/3 and 48/12 as well.
The direct calculation passed every middle and refinement test. Its largest
middle discrepancy in the impedance slope was 0.066%. It retains the
ring factor in radiation, whereas GN 2 uses a line. The fields are
$E_\phi(60°,90°)$ and $E_\theta(37°,0°)$ with the outgoing wave removed.
The 48/12 rows also vary the reflected radius model on the same mesh.

## How much does the radius matter?

Within the [same 512-mode basis](correction.csv), compare each
approximation with the full circular average. The table gives the
absolute change in complex feed impedance in ohms. Start with a direct
axial calculation, then add the static ring correction and finally
the dynamic term [derived for one short wire](../earth/derivation.md#horizontal-tube-correction).

| Medium | $H/r$ | Axis | + static | + dynamic |
|---|---:|---:|---:|---:|
| Soil | 3 | 0.141 | 0.00574 | 1.53e−6 |
| Sea | 3 | 0.0860 | 0.00598 | 1.07e−6 |
| Stress | 3 | 0.0467 | 0.00463 | 6.97e−7 |
| Soil | 1.05 | 4.25 | 0.0645 | 4.58e−5 |
| Stress | 1.05 | 0.707 | 0.0190 | 9.30e−6 |

The largest axial impedance discrepancy was 0.638%. The much larger
GN 2 misses point to the reflected kernel as the first thing to fix.
The radius term matters more when optimizing height.

The worst relative slope discrepancy fell from 1.76% to 0.0408% with
the static term and 0.000021% with the dynamic term. The final
differences are smaller than the movement under basis refinement.
They measure agreement on the same grid.
They do not establish absolute accuracy to micro-ohms.

## One circular average survives in the free-space work

On the mixed calculation with Antsolve's direct block and full ring
reflection the largest power residual was 0.00195%. It barely changed
with mesh refinement. The [free-space check](power.py) explains why.
For a **straight, constant-radius** wire the reduced
[Green function](../../../antsolve/solvers/integrals/edges.py) samples
a line source at transverse distance $r$. That is one circular average.
The [local static correction](../../../antsolve/solvers/integrals/cylinder.py)
contributes no real work in free space.

At 3 mm in the stress case, take the solved 12/3 current and compare
its free-space radiation integral with work in the direct block. Use
one factor $J_0(kr\sin\theta_x)$ for each ring average, with $\theta_x$
measured from the wire. Relative to accepted power, a line gives
$+1.94735\times10^{-5}$ excess, two factors give
$-1.94733\times10^{-5}$ and one factor gives $+1.82\times10^{-14}$.
The two-factor result accounts for the whole power residual. This is
a consistency test. A physical ring uses the same current distribution
when emitting and receiving.

## What a converged ring current leaves out

The air gap at the lowest height is 50 μm. In every case the current is
axial and uniform around each cross section. The solver can move current
along the tube, but it cannot put more of it on the underside.

The distinction can be large. As a separate limiting example, put an
infinite circular wire in vacuum over a perfect conductor. Mirror it to
make the [differential pair](../pair/README.md#differential-pair). The
[exact transverse solution](https://arxiv.org/pdf/2305.11827#page=17)
gives line impedance proportional to $\operatorname{acosh}(H/r)$.
Uniform circular charge replaces this with $\log(2H/r)$, from the
difference between the mean self and image logarithmic potentials. At
$H/r=1.05$ those differ by a factor of 2.36. This illustrates the model
risk. It gives no estimate of the feed error for the finite dipole over
lossy soil.

Next, compare the [angular and hoop currents](../coupled/README.md) of a
finite tube and its perfect image with this restriction at fixed height.
Extend that check to the transverse electric and magnetic projections over
lossy media. Electrical contact, buried wire, material uncertainty and
a physical feed gap remain outside this experiment.

## Reproduce

Run from the repository root with NumPy and SciPy. The last two commands
also need Torch. The check evaluates live cases without reading the saved
results. Regenerate the two reference tables before the comparison when
changing the cases or integration rules.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m experiments.physics.lowwire.study --check
python -m experiments.physics.lowwire.study reference --write
python -m experiments.physics.lowwire.study comparison --write
python -m experiments.physics.lowwire.power
```

[Integration notes](method.md) give the normalization and controls.
The synthetic media use the package's conductivity conversion.
The only existing numerical data read in reference generation are
the [archived 100 mm row](../../solvers/default/evidence/earth-reference.csv)
for a check after solving. No measured or external solver data enter
the matrices.

In the CSVs, errors are fractions. Fields are complex $rE$ samples in
volts with outgoing phase removed. Slopes are $dZ/d\log H$ in ohms.
`balance` means outgoing ring power divided by accepted power minus one.
`soil` is accepted less sky power, minus reference transmission, divided
by reference accepted power. Blank entries mark unevaluated quantities.
