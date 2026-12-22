# What a dielectric cube would change at first order

**The location of the wire end matters.** In the [planned experiment](../../../research/physics/first-experiment.md)
without its plate, the Antsolve wire field on 84 cuts gives all three sensitivities
within 0.007% of an independent open-cylinder calculation. Bring the cube
to 1 mm from the metal with its top face level with the rim, and the
sensitivity to sliding along the wire misses by **6.74%**. Averaging the
field over a ring of source positions cuts that error to **0.113%** on
the same mesh. This is a projection test in free space. No production code
changed.

## A target for the coupled solve

Take the open PEC tube of radius 1 mm from $z=-250$ to $+250$ mm at
299.792458 MHz. Apply 1 V peak along $+z$ over the middle $500/21$ mm of
uninterrupted metal. Hold this width fixed. Let $e$ be its bare electric
field divided by the complex current averaged over that interval.
Center the 80 mm cube at $(-75,25,155)$ mm, 34 mm clear of the tube.
At $\chi=\epsilon_r-1=0$, reciprocity gives

$$
S=\partial_\chi Z=-j(k/\eta)\int_D e\cdot e\,dV,\qquad
T_i=\partial_{i_c}S=-j(k/\eta)\left(\int_{D_{i+}}e\cdot e\,dA-
\int_{D_{i-}}e\cdot e\,dA\right).
$$

Use $e^{j\omega t}$, $k=6.283185308 f_{\rm MHz}/299.8$ rad/m and
$\eta=376.73$ Ω. The dot product has **no conjugation**. The two faces are
at larger and smaller Cartesian coordinates in that order. These are
derivatives of the material response, since the empty cube can move
without affecting $Z$. See [Pávó et al., Eq. 10](https://real.mtak.hu/85341/1/Efficient_Perturbation_Method_for_Computing_Two_Port_Parameter_Changes_u.pdf#page=2).

| Quantity | Bare cylinder, 1,024 modes | Antsolve, 40 + 4 + 40 cuts |
| --- | ---: | ---: |
| $Z$ (Ω) | 85.01334 + j49.35753 | 85.01256 + j49.35973 |
| $S$ (Ω) | 0.652445 + j2.658798 | 0.652401 + j2.658753 |
| $T_x$ (Ω/m) | 14.93759 + j109.34307 | 14.93555 + j109.34252 |
| $T_z$ (Ω/m) | 14.46893 + j25.90308 | 14.46773 + j25.90174 |

The [protocol](protocol.md) reserved $z$ translation as a check. At the
nominal location, centered differences of independently shifted volume
integrals at ±1 mm miss the two face derivatives by 0.0577% and 0.00590%.
At ±0.03125 mm these fall to 0.0000562% and 0.00000577%. All relative
errors use the magnitude of the complex difference divided by the
magnitude of the reference.

## Why the rim catches a problem

With the cube center at $z=155$ mm, reducing the clearance from 34 to
10, 4 and 1 mm leaves all three errors below 0.007% at 84 cuts. Our
[prediction](protocol.md) that smaller clearance would degrade the slopes
missed the importance of **where** the close approach occurs. In a follow-up
we moved the center to $z=210$ mm. The top face now samples the strong
field of the open edge. Here are the $T_z$ errors relative to the spectral
tube, from [rim.csv](rim.csv).

| Surface gap (mm) | Tube current placed on axis | Antsolve, 84 cuts | Antsolve field averaged over a ring |
| ---: | ---: | ---: | ---: |
| 34 | 0.0307% | 0.0328% | 0.00211% |
| 10 | 0.366% | 0.375% | 0.00975% |
| 4 | 1.54% | 1.56% | 0.0218% |
| 2 | 3.40% | 3.46% | 0.0683% |
| 1 | 6.63% | 6.74% | 0.113% |

At 1 mm the tube gives $T_z=105.657+j142.466$ Ω/m. Collapsing just its
emitting rings to the axis gives $102.376+j131.176$ Ω/m while keeping
the same port and axial current. The corresponding $S$ and $T_x$ errors
are only 0.0714% and 0.252%. A check confined to those two could miss
the problem. A ±1 mm displacement also gives a 3.04% differencing error
here. It falls to 0.00086% at ±0.015625 mm using the two thin volumes
that remain after cancelling overlap.

[The ring trial](wire.py) shifts the source axis to 32 azimuths and
averages the resulting vector fields **before** squaring. On 21, 42, 84
and 168 cuts its $T_z$ error at 1 mm falls through 0.336%, 0.223%,
0.113% and 0.0463%. The ordinary line projection still misses by 6.65%
on 168 cuts. Doubling the azimuth samples changes the 84-cut ring result
by less than $10^{-9}$ relative. Refining the face quadrature changes it
by less than $2\times10^{-8}$.

**Follow-up.** The [coupled calculation](../joint/README.md) checks
signs, normalization and translation at the nominal placement.
Add the rim placement to distinguish
line and ring coupling. Test the same ring averaging in the reciprocal
receive block. An unloaded, straight, axially driven cylinder is rotationally
symmetric. A plate or finite dielectric can excite additional angular
currents. This experiment cannot validate that response, multiple scattering,
or an arbitrary feed model.

## Independent integration and checks

[reference.py](reference.py) takes the [global tube solution](../../galerkin/reference.md)
with total axial current $I$ normalized to 1 A at the port. Write $L$ for
half-length, $x=z/L$, $h=r/L$, $b=a/L$, $\kappa=kL$ and
$t=\sqrt{|\kappa^2-q^2|}$. At $h>b$, azimuthal averaging of the Green
function gives its axial Fourier transform by
[Graf's addition theorem](https://dlmf.nist.gov/10.23.E7) and its
[modified form](https://dlmf.nist.gov/10.44.ii),

$$
G(q,h)=\begin{cases}
-jJ_0(bt)H_0^{(2)}(ht)/4 & q<\kappa,\\
I_0(bt)K_0(ht)/(2\pi) & q>\kappa.
\end{cases}
$$

For $\widehat I(q)=\int_{-1}^1 I(x)e^{jqx}\,dx$ the exterior field is

$$
\begin{pmatrix}e_r\\e_z\end{pmatrix}
=\frac{-j\eta}{\pi\kappa L}\int_0^\infty\widehat I(q)
\begin{pmatrix}-q\,\partial_hG\sin(qx)\\
(\kappa^2-q^2)G\cos(qx)\end{pmatrix}\,dq.
$$

Setting $b=0$ only here isolates the emitter approximation. Split the
spectrum at $\kappa$, grade both sides of the branch point and retain the
evanescent spectrum through at least $q=\kappa+36/\min(h-b)$. For the
volume integral, compute the angle covered by the transverse rectangle at
each radius, then integrate in radius and height. Grade near tangencies,
drive boundaries and rims. Integrate $x$ faces with $y=|x|\sinh u$.

- [bare.csv](bare.csv) records 128–1,024 modes, 21–168 Antsolve cuts, control
  runs and displacement steps. At both nominal and close-rim placements,
  summing changes from 512 to 1,024 modes, doubling the operator cutoff,
  changing field tail and spectral order, and raising cubature order gives
  under $2\times10^{-6}$ relative per slope. This is observed variation.
- [Direct spatial integration](check_fields.py) of the dyadic Green function
  on physical rings agrees with the Fourier field to $10^{-12}$ relative
  at five points, including two 1 mm from the metal by the rim. For a
  fixed 48-mode current, a Cartesian tensor rule using that spatial field
  agrees in all three slopes to $10^{-7}$ relative. The 1,024-mode
  Cartesian check in the CSV uses the Fourier field.
- The [focused checks](checks.py) also verify 1 A normalization, radiated
  power, reflection and scaling. Doubling every length while halving
  frequency preserves $S$ and halves each $T_i$.

## A separate feed sensitivity check

[Ilić et al., Fig. 6](https://www.engr.colostate.edu/~notaros/Papers/2009_Higher%20order%20hybrid%20FEM-MoM.pdf#page=6)
place a 1 m long, 1 mm diameter wire beside the center of a 1 m cube.
We interpret the 1 cm dimension as axis to face, giving 9.5 mm clearance.
Their model uses a lumped generator and $\epsilon_r=2$. [ilic.csv](ilic.csv)
uses their dimensions and two assumed distributed drives, both with
$\epsilon_r=1$ for the derivative. It makes no comparison with the loaded
curve.

| MHz | $S$ for 10 mm drive (Ω) | $S$ for 47.62 mm drive (Ω) | Relative change in $S$ | Relative change in $\partial_\chi Y=-S/Z^2$ |
| ---: | ---: | ---: | ---: | ---: |
| 150 | 4.92 + j98.24 | 3.42 + j97.63 | 1.65% | 0.145% |
| 275 | 29.67 − j1595.72 | 1033.54 − j870.46 | 77.6% | 3.86% |

Relative changes use the 10 mm drive as the reference. Increasing from 512 to 1,024 modes
changes $S$ and $T_x$ by at most 0.031%. Symmetry gives $T_z=0$. Near
the high impedance at 275 MHz, check the bare feed and compare both
admittance and impedance derivatives before interpreting disagreements.

## Reuse and reproduce

From the repository root with NumPy, SciPy and PyTorch available, run

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m unittest experiments.physics.cube.checks
python -m experiments.physics.cube.check_fields
python -m experiments.physics.cube.study bare > /tmp/bare.csv
python -m experiments.physics.cube.study rim > /tmp/rim.csv
python -m experiments.physics.cube.study ilic > /tmp/ilic.csv
```

The independent reference itself needs only NumPy and SciPy.

```python
from experiments.physics.cube.reference import Cylinder

tube = Cylinder(1024)
S, Tx, Tz = tube.slopes()
E = tube.field([[-0.075, 0.025, 0.155]])  # Cartesian V/m for 1 A
```

Use `tube.slopes(center_m, side_m, order=24)` for a moved cube on one side
of the wire in $x$ whose $y$ interval includes zero. Field points must
have radial distance greater than the tube radius. `BareWire()` from
[wire.py](wire.py) has the same interface on the 84-cut Antsolve mesh.
