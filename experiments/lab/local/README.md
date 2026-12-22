# A local PEC check on a round wire

At 7.1 MHz, adding a second angular current harmonic to the two wires changed
the doublet's feed impedance by **0.000085 Ω**. The tangential field in
angular orders the wire could not represent fell from **30.63 to 0.59 mV/m**
on a complete span. The feed alone offered little indication of the change.

An undriven perfect conductor must have zero tangential electric field.
The [local check](../../../antsolve/solvers/joint/_resolution.py) estimates
the surface RMS of the residual from one solved current. All reported
fields are peak phasors, in V/m, averaged in mean square over area.

## Choosing a span

Use consecutive panels in path order on a straight part of a round PEC
tube. Both immediate neighbors must also be straight and free of drives.
Use a free-space transmitting solution. The check requires air out to
1.02 times the radius, so it can decline a close approach to other bodies.
Here is a small [dipole control](dipole.py) with the sampling counts doubled
internally from two to four axial rings and six to twelve angles.

~~~python
from antsolve import Antsolve
from antsolve.solvers.joint import round_dipole

wire = round_dipole(
    (0, 0, -0.5), (0, 0, 0.5), 0.0024, 0.04,
    m=0, arm=4, parts=1, grading=1,
)
state = DefaultSolver().solve_surfaces(wire, frequency_hz=145e6, order=6)
check = state.pec_residual(1)
print(check.total_v_m, check.ring_change_v_m, check.omitted_v_m)
~~~

The default for angular order $m$ starts at $\max(6,2m+2)$ angles.
For $m\le2$, the default costs 288 exterior evaluations per panel.
The [axisymmetric control](dipole.csv) uses just two angles before doubling.

Use the same **physical length and location** when changing the mesh.
Omitted angular content suggests trying a higher angular order. A large
change on doubling ring count suggests verifying the measurement with
more rings before comparing meshes. The output stays in absolute units,
including at nulls. There is no universal threshold for accepting a mesh.

## The 50 mm support installation

The [doublet](../../../examples/feeder_clearance.py) has a 1 V peak drive,
1 mm wire radius, 50 mm center spacing and a floating support at 50 mm
clearance. The table compares identical solved currents. The
[paired-ring estimate](../../field/local/README.md#which-local-check-is-useful)
uses charge jumps, a predicted hoop slope and two rings measuring the
missing angular orders. The [integrated reference](../../field/local/method.md)
uses modal surface limits and explicit integration of the singular part.
These are checks on numerical postprocessing of the fixed currents.

Combined residuals in mV/m on the +y leg, with angular orders through 2.

| Height (m) | Panel (mm) | Paired rings | Local check | Integrated |
| --- | ---: | ---: | ---: | ---: |
| 13.04–14.30 | 1260 | 104.718 | 105.110 | 105.052 |
| 13.04–14.30 | 630 | 52.791 | 52.430 | 52.449 |
| 13.04–14.30 | 420 | 35.301 | 35.010 | 34.993 |
| 1.70–2.96 | 1260 | 23.209 | 25.555 | 25.078 |
| 1.70–2.96 | 630 | 11.725 | 11.477 | 11.686 |
| 1.70–2.96 | 420 | 7.890 | 8.864 | 8.607 |

On the first row, plain axial samples give 0.817 mV/m. Reconstructing
the seams gives 6.089 mV/m against 6.091 integrated. The coarsest
panel is 1,260 radii long, and an ordinary Gauss rule misses most
of each narrow peak.

The support ends at 2 m inside the lower span. **The combined result
can hide a poorly resolved component.** On the 420 mm panels there,
the reconstructed axial field is 3.503 mV/m against 2.791 integrated,
a 25.5% discrepancy. The combined result differs by 3.0%. Doubling the
rings from two to four moves the combined result by 0.849 mV/m. On
the 1,260 mm lower panel, eight rings give 25.220 mV/m.

On the +y leg at 8.00–9.26 m, varying the angular order at each fixed
axial mesh gives the following figures in mV/m.

| Panel (mm) | Angular order | Omitted | Local check | Integrated |
| ---: | ---: | ---: | ---: | ---: |
| 1260 | 0 | 1488.578 | 1488.582 | 1488.55 |
| 1260 | 2 | 0.589 | 70.388 | 70.488 |
| 630 | 1 | 30.634 | 46.774 | 46.774 |
| 630 | 2 | 0.590 | 35.358 | 35.359 |

Across the eight cases at 8.00 and 13.04 m, including a reverse-path
check on the −y wire, combined RMS differs by at most 0.143% from the
integrated reference. At identical Gauss stations, the largest discrepancy
in raw axial, raw hoop and omitted RMS against the modal evaluator is
$4.79\times10^{-8}$ V/m across all twelve records.

## What happens on shorter panels?

A second series changes the radius of the 1 m dipole while keeping
the 120 mm panels fixed. It compares one panel at −0.38 to −0.26 m
with a direct graded integral of its surface field. The latter uses
76 nodes per half-panel, checked against 48. The radius changes the
physical problem, so each comparison uses its own solved current.

| Panel length in radii | Integrated (V/m) | Four rings | Eight rings |
| ---: | ---: | ---: | ---: |
| 2.5 | 0.9161 | +2.92% | +0.28% |
| 10 | 1.9446 | +3.22% | +0.26% |
| 50 | 3.3254 | +4.96% | +0.59% |
| 250 | 5.2482 | +2.84% | +1.01% |
| 1260 | 8.4520 | +0.95% | +0.51% |

## How the check handles a seam

At every interior Gauss ring, sample both tangential components from the
air side at $h,2h,4h,8h$ with $h=0.0025\min(a,1/k,d)$, where $a$ is
the radius, $k$ the wave number and $d$ the distance to the nearer cut.
Use $(8E(h)-6E(2h)+E(4h))/3$ before taking magnitudes. The approach
change is the RMS complex difference on doubling $h$. The angular and
ring changes are the absolute differences in combined RMS on independently
doubling either sampling count, holding the other fine.

The [round basis](../../../antsolve/solvers/joint/round.py) allows a jump
in $q=2\pi a\,\mathrm{div}_S J/k$ at a cut. For one angular basis function
$b$ of order $j$, let $A=-i\eta\,\Delta q/(4\pi^2a)$ for its coefficient,
with the jump taken in path order. Define the dimensionless distance $t$
to the cut in radii, and $D^2=t^2+4\sin^2(\alpha/2)$. The static ring
potential and a primitive for $j>0$ are

$$
P_j(t)=\int_0^\pi \frac{\cos(j\alpha)}{D}\,d\alpha,\qquad
F_j(t)=\int_0^\pi \cos(j\alpha)\log\left(\frac{1+D/t}{2}\right)\,d\alpha.
$$

The derivative of the logarithm is $1/D-1/t$. Its second term integrates
to zero for $j>0$. The [field equations](../../field/local/method.md)
give a local axial term $A b P_j(t)$ and hoop term $\pm A b' F_j(t)$,
positive at a left end and negative at a right end. The constant mode
has zero hoop term. The axial logarithm has finite integrated square.

Sum both ends and all modes to form $S$. Reconstruct the complex field
as $S+\mathcal I(E-S)$, where $\mathcal I$ interpolates from the interior
rings. Integrate the square on both halves with fourth-power grading.
This retains cross terms, which matter on short panels. The seam output
measures the RMS of $S-\mathcal I S$. The raw outputs use $\mathcal I E$.
The omitted RMS uses a discrete Fourier projection above the retained
angular order. These orders are already included in the total. Finite
angle sets can alias higher orders.

This models rapid local variation. Smooth remainders can still vary
quickly near other conductors and the static profiles approximate only
the local singular terms. The sampling changes give no error bound on
the field, feed impedance, gain or physical model.

## Replay

Run the comparison with the standard library alone.

~~~sh
python -S -m experiments.lab.local.assess
~~~

For the saved doublet records we reused the five prior solved-current
snapshots after checking geometry, excitation and material, then evaluated
the new method. A fresh run from the checkout solves each case once.
The full doublet cases require more memory and time than the dipole.

~~~sh
out=.build/local-check
mkdir -p "$out"
python -m experiments.lab.local.dipole --output "$out/dipole.csv"
for grid in mean wire_angular wire_axial fine wire_finer
do
    python -m experiments.lab.local.measure "$grid" --output "$out/$grid.csv"
done
python -S -m experiments.lab.local.assess --folder "$out"
~~~
