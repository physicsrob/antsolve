# What changes when the jacket current moves to the metal surface?

The projection has little effect at the nominal wall, 199.5 mm from
the jacket. At nine points on its near face the largest relative
changes were $6.97\times10^{-7}$ for $E$ and $4.11\times10^{-8}$ for $H$.
The largest change in far $E$ over 24 sky directions was
$3.65\times10^{-9}$. For the straight dipole the change was
$2.21\times10^{-8}$ broadside and reached $7.33\times10^{-5}$ at
75° off broadside.

Close to a tip or drive edge, allow for several percent error from
the projection alone. The table gives the **larger relative change in
$E$ or $H$, in percent**, along an outward radius. Each column gives
the air gap from the jacket surface in units of outer radius $b$.

| Probe | 0.5 | 1 | 2 | 5 | 10 | 20 | 40 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Doublet lower bend | 1.21 | 0.890 | 0.563 | 0.227 | 0.091 | 0.032 | 0.011 |
| Doublet tip | 4.94 | 2.24 | 0.796 | 0.193 | 0.060 | 0.015 | 0.004 |
| Dipole drive edge | 5.05 | 3.40 | 1.75 | 0.421 | 0.094 | 0.020 | 0.009 |
| Dipole tip | 5.77 | 2.93 | 1.32 | 0.344 | 0.104 | 0.033 | 0.012 |

The straight feeder leg and mid-arm dipole probes stayed below 0.019%
at every gap. Across all six locations the changes stayed below 0.422%
at the sampled gaps of $5b$ and above, and below 0.033% from $20b$
(30 mm on the doublet and 37 mm on the dipole). These observations
apply to the sampled fields. They give no general clearance guarantee
and leave the accuracy of the solved currents open.

These fractions use the combined wire and jacket field. Relative to
the jacket term alone, the same differences reach 0.30% at the wall
and 29% in the dipole far field. At the dipole tip with a gap of
$0.5b$, the magnetic field difference is 5.5 times the jacket term.

## Hold the solution fixed

The [projection](../../../antsolve/solvers/joint/_projected.py) puts the
leading moments of the polarization current on the original metal tube.
Compare its fields with those of the current throughout the annulus.
Keep every solved coefficient fixed. Both calculations have the same
errors in the fitted currents, material profiles and mesh.

Use a 1 V peak feed, perfect metal and a jacket of relative permittivity
$2.3-j0.01$ in both cases.

* The [7.1 MHz doublet](../site/protocol.md) has metal and jacket radii
  of 1 and 1.5 mm. Use the 98-panel mesh with first harmonics, the
  nominal wall with an $8\times1\times16$ grid, and soil.
* The [straight dipole](../axial/routed.py) is 203.2 mm long with a
  2 mm drive, metal and jacket radii of 0.315 and 1.85 mm, and length
  $0.422578$ wavelengths. Use 104 panels with axial symmetry in free space.

The wall and soil affect the solved currents. For near probes, compare
the direct fields from the wire and its insulation alone. In the sky
include their reflection from the soil too. The wall's own radiation is
excluded throughout. A wall sample measures the incident field from the
wire before reflection, at the position of the wall face.

## Direct integration

[Restore](../extension.py) the radial flux coefficients from the two
material energy minimizations in reverse order. Write $J$ for metal
current and $kP$ for volume polarization current with coefficients $p$.
At an exterior point use the retarded Green function $G=e^{-jkR}/(4\pi R)$ and integrate
the two fields of the jacket,

$$
E_P=-j\eta\int (k^2G\,P+\nabla\nabla G\cdot P)\,dV,\qquad
H_P=k\int \nabla G\times P\,dV.
$$

The second derivative of $G$ includes the effect of all bound charges
by integration by parts, including those on the two annular ends. In
the far field integrate the transverse component of $P$ with phase
$e^{jk\mathbf n\cdot\mathbf x}$. Add the metal field of $J$. The
[comparison](study.py) takes the Euclidean norm of the complex vector
difference from the field of $J+Wp$ and divides by the norm of the
direct result.

The [samples](sources.py) use 9 and 13 Gauss points in arclength,
52 and 68 in radius graded near both surfaces, and periodic angular
quadrature refined near probes. Bisect a strip when its half-length
exceeds 45% of the distance from its midpoint on the axis to the nearest
probe minus the jacket radius. Verify the volume integral of $|P|^2$
against the solved jacket heat and the integrated current against the
projected dipole. [Analytic checks](test_projection.py) cover a point
dipole and a uniformly polarized annulus.

[Data](results.csv) give unit vectors for far directions and metres for
probe positions. Magnitudes and absolute differences use V for far $rE$,
V/m for near $E$ and A/m for $H$. The jacket column contains the
magnitude of the volume term alone. The quadrature column records the
change of the direct result divided by the same field norm. Raising
the volume quadrature order changed each result by less than
$4.2\times10^{-12}$ on this scale. Both calculations use the same
surface integration for the metal.

~~~sh
python -S -m experiments.sleeve.projection.check
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m unittest experiments.sleeve.projection.test_projection
python -m experiments.sleeve.projection.study
~~~
