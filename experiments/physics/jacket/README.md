# Where an insulating jacket changes a wire solve

**A concentric jacket can be reduced to a one-dimensional charge operator on
a straight uniform run. Its ends and its neighbours need separate physics.**
On the 203.2 mm coated dipole below, the reduced operator predicts the
resonance of a full Maxwell calculation with an infinite sleeve within 0.05%.
Terminating the sleeve at the ends of the metal moves resonance ten times
as much. Neither idealized geometry reproduces the published measurement.

These are research calculations following the
[insulated-wire proposal](../../../research/physics/insulated-wires.md).
Only the charge test uses Antsolve's actual basis. No solver or deck behaviour
changes here.

## Two ways to get negative electric energy

[Richmond and Newman](https://ntrs.nasa.gov/citations/19760038321) relate
insulation polarization to wire charge. The local radial approximation in
the [Galerkin proposal](../../../research/physics/insulated-wires.md#what-the-literature-gives-us)
subtracts a fixed amount from the bare electrostatic kernel. Let $a,b$ be
the metal and jacket radii, $d=b/a$, $x=|p|a$ for axial wavenumber $p$, and
$G=2\pi\epsilon_0$ times potential per unit line charge. The air kernel is
$I_0(x)K_0(x)$. The local change is $(1/\epsilon_r-1)\log d$.

[The annular Poisson solution](annulus.py) matches potential and normal
displacement at the jacket, with a unit charge jump at the metal sheet.
For positive real permittivity its quadratic form is positive by the field
energy identity. The change tends to the local value at long wavelengths.
At short wavelengths the *ratio* to air tends to $2/(1+\epsilon_r)$.
[Checks over 65 axial wavenumbers](kernel.csv) cover both limits, vanishing
thickness, air, loss and derivatives.

1. **A real graded rim breaks the local correction.** For 21 requested
   intervals the first [Antsolve spline](../../../antsolve/solvers/sinusoidal.py)
   spans $0.480a$. Its normalized charge energy is +0.03111 in air,
   **−0.96953** with the local correction and +0.01841 with the annular
   kernel. The centre spline is positive in all three. [Four mesh sizes](energy.csv)
   give the same sign pattern. We integrate the squared Fourier transform
   of the spline derivative against $G$, divided by the spatial derivative
   norm squared. The omitted tail estimate uses the remaining Parseval
   weight and $G_{\rm air}<1/x$. A reactive error like this can pass a
   real-power check.
2. **Clipping the annular correction at a stripped end also fails.**
   A triangular current of unit height on $[-h,h]$ has opposite charges
   in its halves. Applying the kernel difference only to the left half
   leaves an uncompensated net charge in the correction. For
   $1/a\ll |p|\ll 1/h$ the bare pair cancels while the negative correction
   integrates like $-\log(a/h)$. At $h/a=0.05$ the [dimensionless energies](transition.csv)
   are 0.44146 in air, 0.26560 fully coated and **−0.01688** clipped.
   A separate axisymmetric Poisson solve for the physical step gives
   **+0.36093**, between the two uniform limits. These numbers use
   $a\int |\widehat{I'}|^2G\,dp/(2\pi)$, a different normalization from
   the spline test. The Poisson controls agree with both uniform kernels
   within 0.00006.

## What shifts the dipole resonance?

[Jiao et al., figure 7 and p. 7](https://engineering.purdue.edu/~djiao/publications/RadioSci_characteristics.pdf#page=6)
give $L=203.2$ mm, $a=0.315$ mm, $b=1.85$ mm and $\epsilon_r=2.3$.
We use peak phasors with $e^{j\omega t}$, an open-ended PEC tube, air
inside and a uniform 1 V impressed drive across 2 mm of continuous metal.
The drive span is our assumption. We hold it fixed through refinement.
[Resonance](resonance.csv) means the first zero of input susceptance.

| Geometry and calculation | $L/\lambda$ | Conductance, mS |
| --- | ---: | ---: |
| Bare spectral tube | 0.475887 | 13.900 |
| Bare Maxwell finite elements | 0.475893 | 13.899 |
| Uniform static correction to the dynamic tube | 0.420319 | 17.043 |
| Infinite sleeve, dynamic spectral solution | 0.420516 | 16.980 |
| Infinite sleeve, Maxwell finite elements | 0.420521 | 16.979 |
| Jacket ending flush with metal, Maxwell finite elements | 0.422578 | 17.010 |
| Same, 2 mm stripped around feed | 0.422477 | 17.020 |

The finite jacket lowers resonance **11.2%** relative to bare. The published
susceptance crosses zero near **0.436** for the measurements and **0.432**
for the time-domain curve. Near 0.429 the measured susceptance is about
+5.2 mS and the finite model gives −3.2 mS. [Both components](jiao.csv)
show the discrepancy. The plot alone cannot pin down its cause. Changing
the drive from 1 to 4 mm shifts the calculated crossing by only 0.00025.
Exposing 2, 4 or 8 mm of metal at *each tip* gives 0.42624, 0.42893 or
0.43347. These are sensitivity probes. We have no evidence that the fixture
had exposed tips.

### Independent calculations

* [Spectral](spectral.py) uses the [open-tube modal reference](../../galerkin/reference.py)
  with 192 odd modes. The static version adds $G-G_{\rm air}$ to the charge
  term only. The dynamic version solves for $E_z$ with radial wavenumbers
  $\alpha_i=\sqrt{p^2-k_0^2\epsilon_i}$, matching $E_z$ and
  $H_\phi=j\omega\epsilon_0\epsilon_i E'_z/\alpha_i^2$ with the prescribed
  current jump at the metal. A contour above the positive real axis selects
  outgoing waves. Both use the analytic large-$p$ tail. For very thin
  jackets the cutoff must resolve the inverse thickness. We only use the
  bare limit at zero thickness and leave its rim derivative undefined.
* [Maxwell finite elements](maxwell.py) solve
  $\nabla\cdot[(\epsilon_r r)^{-1}\nabla Q]+k_0^2 Q/r=0$ for
  $Q=2\pi r H_\phi$ on a meridian. Two traces at the sheet give the metal
  current by their difference. The drive imposes $E_z=-1/g$ on both
  traces over span $g$. The outer boundary uses
  [complex coordinate stretching](https://experts.illinois.edu/en/publications/perfectly-matched-layer-in-cylindrical-coordinates/).
  At $L/\lambda=0.435$, the dynamic sleeve admittances from the two
  methods differ by 0.0024 mS. [Convergence](convergence.csv) varies
  modes, spectral cutoff, element degree, refinement and absorbing region.
* [Power and gradients](power.csv) use $\epsilon_r=2.3-j0.1$ at the same
  frequency. Static accepted power of 5.97925 mW equals 5.59397 mW radiated
  plus 0.38528 mW from direct radial integration of dielectric loss.
  The finite model's Poynting flux through vacuum plus heat agrees with
  port work within 3.1 ppm. The unconjugated field products give sensitivities,
  while squared magnitudes give heat. Permittivity and loss tangent
  derivatives in both models and the static $b/a$ derivative of complex
  admittance agree with finite differences
  within $10^{-6}$ relative. This verifies derivatives of each model.
  The two permittivity sensitivities themselves differ by about 12%.

## What a second wire changes

[Two-dimensional angular harmonic matching](pair.py) solves for equal and
opposite line charges with equipotential metal and continuous displacement
at each jacket. For charges $\pm 2\pi\epsilon_0$, half voltage $V$ gives
$C'=\pi\epsilon_0/V$. With $A=\operatorname{acosh}(D/2a)$ at centre spacing
$D$, quasi-TEM speed is $c\sqrt{V/A}$ and impedance is
$\eta_0\sqrt{VA}/\pi$. We give the self-only approximation the exact bare
pair solution, then add the local long-wave change to $A$.
For $b/a=2$ and $\epsilon_r=4$, it overpredicts both quantities by
[0.10% at $D=10b$ and 17.6% at $D=2.02b$](pair.csv). The latter impedance
is 124.3 Ω versus 105.7 Ω. This is a low-frequency differential pair test.
Common-mode radiation, spacers and bends remain open.

## Decisive next experiment

Project a single electrostatic solve across a complete termination,
$T^\mathsf{T}K(\epsilon_r)^{-1}T$, where $T$ maps charge to the field mesh.
Use the same domain and charge map for its air control. Verify positivity
of the **combined** operator after any subtraction or compression.
Compare flush, stripped and overhanging jackets against the finite Maxwell
model, then use measured bare and coated sweeps with documented feed plane,
tip geometry and material data. Use the angular pair solution to test mutual
coupling before applying this to close ladder line.

## Reproduce

From the repository root with NumPy, SciPy and the project's PyTorch installed,
use one BLAS thread. The first command runs focused checks. The second
regenerates the eight CSV tables.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m experiments.physics.jacket.study --check
python -m experiments.physics.jacket.study --write
```

The coordinates in [study.py](study.py) are manual readings of the figure,
using a 320 dpi page 6 crop at (1240,1860) of size 1180 × 1050 pixels.
Approximate reading precision is ±0.003 in $L/\lambda$ and ±0.2 mS vertically,
with greater ambiguity on steep or overlapping curves. These are plot
reading estimates only. The PDF SHA-256 was
`50bab1138f2d1f443ab08fad0620bb1a382052e42fbdad343f5a5ccd71788aae`.
