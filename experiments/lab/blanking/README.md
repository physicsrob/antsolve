# Why does the time-domain curve cross zero near 638 MHz?

**The published curve is shifted and broader.** Its first descending
susceptance zero is about 14 MHz above the reference Maxwell solution.
Simply moving the calculated curve along the frequency axis leaves
too much conductance near the peak. Cutting off the calculated current
early enough to move the zero leaves too little.

The comparison is with the **numerical lines** in
[Jiao, Jin and Shang, Figure 7](https://engineering.purdue.edu/~djiao/publications/RadioSci_characteristics.pdf#page=6).
The stars are a [separate measurement record](../fixture/README.md).
Use the [eleven line readings](../fixture/trace.csv) in their own
coordinates, $x=L/\lambda_0$ and $Y=G+jB$ in mS. A reading allows
$\pm0.00247$ in $x$ and $\pm0.096$ mS vertically. These allowances
describe reading the scan. The paper gives no numerical uncertainty
for the calculation.

| First descending $B=0$ | $x$ | MHz |
| --- | ---: | ---: |
| Published numerical trace | 0.43217 | 637.6 |
| Graph reading interval | 0.42945–0.43490 | 633.6–641.6 |
| Open PEC tube, 2 mm voltage span | 0.42258 | 623.5 |
| Solid PEC rod, 2 mm surface drive | 0.42253 | 623.4 |
| Solid PEC rod, 10.16 mm surface drive | 0.42215 | 622.8 |

All cases use the published 203.2 mm length, 0.315 mm metal radius,
1.85 mm jacket radius and relative permittivity 2.3. We assume the
coating ends flush with the metal. We convert $x$ using 299,792,458 m/s
as in the graph calibration. The project's 299.8 Mm/s convention changes
the open-tube result from 623.45 to 623.47 MHz.

## What the paper says about the feed

The [antenna paper, pp. 3–5](https://engineering.purdue.edu/~djiao/publications/RadioSci_characteristics.pdf#page=3)
uses characteristic splitting, second-order upwind **finite differences**
and a two-stage Runge–Kutta update. It evolves radius-weighted fields
including $\rho B_\phi$. The PEC side and ends have separate boundary
conditions. At the outer boundary incoming fluxes are zeroed. Stencils
crossing a boundary revert to first order.

For the first, **bare** dipole the authors fill a central span of $L/20$
with PEC, apply magnetic surface current $V/d$ over width $d$, and
Fourier transform the feed current and voltage. They specify 40 and 20
points per shortest wavelength in the near and far regions, with
$\Delta t=\Delta s/(3c)$. Figure 1 shows part of the bare current history.
Its horizontal plotting extent does not establish the Fourier record
length.

For the [coated dipole, p. 7](https://engineering.purdue.edu/~djiao/publications/RadioSci_characteristics.pdf#page=7)
the authors cite a Gaussian of the form in equation (18).
[Equation (18)](https://engineering.purdue.edu/~djiao/publications/RadioSci_characteristics.pdf#page=5)
gives coaxial TEM fields for a monopole. Equation (19) gives the Gaussian.
This reference leaves the Figure 7 drive, current operator, mesh, outer
boundary location and time record unresolved. The 2 mm span is our
existing reference assumption. The 10.16 mm probe transfers the earlier
bare-dipole rule.

The authors cite a 1999 interface report, CCEM-29-99. Their related
[finite-volume scattering paper, pp. 263–264](https://engineering.purdue.edu/~djiao/publications/Characteristic.pdf#page=7)
reconstructs two interface states using material-specific combinations
of nearby fields in local coordinates. The antenna paper explicitly
mentions continuity of tangential fields. The scattering paper describes
a different calculation and supplies no Figure 7 mesh or drive.

## Which changes survive the conductance check?

* **A frequency scale change fails.** For every constant rescaling
  placing the reference zero inside the published interval, the reading
  at $x=0.42821$ maps to $0.41368$–$0.42379$ on the original curve.
  Even the smallest $G$ there is 16.51 mS. The plotted upper allowance
  is 15.57 mS.
* **A pure shunt susceptance fails.** About +1.10 pF would cancel
  the computed $B$ at the published zero. It leaves $G$ on the upper
  shoulder at most 6.62 mS over $x=0.46097\pm0.00247$. The graph
  requires at least 9.05 mS.
* **A finite magnetic pickup moves the zero down.** On solid PEC with
  the 2 mm span, at $x=0.43222$ the averaged $2\pi rH_\phi/V$ has
  imaginary part −4.46 mS at the metal, −4.62 at the jacket and
  −4.71 at twice the jacket radius. The graph gives −0.019 mS.
  The extra enclosed displacement current has the wrong sign here.
  Across both widths, five radii and centre, edge and average readings,
  all 30 zeros lie between 622.42 and 623.44 MHz.
* **A one-step timing offset is too small under the bare-case rule.** A pure
  current advance would need 17.2° or 74.9 ps. Even if the plotted
  resonance were the highest frequency, the 40-point rule would give
  at most 13.1 ps per step. A uniform step resolving the jacket with
  just one cell would give at most 1.71 ps. There is no evidence of a
  staggered half-step error in the published update.

## A short record can mimic the zero

We synthesized a Gaussian response from the open-tube frequency sweep,
using the pulse width of the bare example. Each time unit is $L/c$,
about 0.678 ns. End times below are measured from the pulse peak.

| End time | Zero, MHz | $G$ at zero, mS |
| ---: | ---: | ---: |
| 5 | 655.79 | 11.08 |
| 10 | 631.50 | 14.37 |
| 15 | 626.62 | 15.89 |
| 20 | 624.89 | 16.57 |
| 40 | 623.51 | 17.01 |

Of [281 end times](stops.csv) at intervals of $0.125L/c$, 18 on
the refined meridian grid yielded a zero in the published interval. Across all
18, an upper bound on $G$ at the near-peak reading, allowing its full
horizontal uncertainty, is **13.98 mS**. The graph requires at least
**15.38 mS**. The second resolution gave 19 eligible times and the
same bound to two decimal places. Applying an exponential weight with
decay time $5L/c$ to voltage and current gives 636.65 MHz but only
7.91 mS at the zero. These tests concern the specified pulse and
windows. They do not identify the authors' record.

## Where to look next

Resolution of the magnetic unknown alone had little effect here.
One radial linear element across the entire jacket changed the zero
by less than 0.5 MHz. **Where the dielectric enters the equations**
can matter much more. Giving the outer half of the annulus the
constitutive response of equal parts air and dielectric moved the
zero to 635.68 MHz. Only 4 of the 11 plotted readings then agree.
The predicted near-peak conductance spans 16.48–16.69 mS over the
horizontal reading allowance, above the 15.57 mS upper limit.
This deliberately large assignment error illustrates sensitivity.
There is no evidence the paper used mixed cells.

The [stencil calculation](method.md#stencil-and-phase) also finds
both phase advance and damping, with different effects near boundaries.
The published information does not uniquely identify a cause. The
most discriminating records to recover are the actual radial and
axial station coordinates, interface and end updates, and the two
time sequences used to form $I/V$. Transforming the same sequences
at several stop times separates record effects from the field update.
With the same mesh and drive, directly comparing the PEC trace,
enclosed magnetic circulation and source work would isolate current
extraction.

## Replay

See the [predeclared probes](protocol.md) and [numerical details](method.md).
The stored checks need only Python. Fresh solves use NumPy and SciPy.
Use a new output directory. The sweep resumes its own checkpoints.

~~~sh
python -m experiments.lab.blanking.check
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
out=$(mktemp -d)
python -m experiments.lab.blanking.sweep "$out"
python -m experiments.lab.blanking.source "$out"
python -m experiments.lab.blanking.window "$out"
python -m experiments.lab.blanking.stops "$out"
python -m experiments.lab.blanking.check "$out"
~~~
