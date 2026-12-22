# What axial refinement can test at a wire surface

**Finding.** Axial refinement reduced the field along the isolated dipole. Every paired or bent example retained a field around the wire. On the doublet feed line the finest mesh gave 0.645 V/m around the wire and just 0.00000130 V/m along it. A straight axial filament has no way to produce an opposing circumferential field on its own cylinder.

## Question and procedure fixed before running the mesh sweep

Can subdividing an axial filament enforce the electric boundary condition around a physical cylinder? Use the ordinary free-space kernel on the five [shared controls](fixtures.py). Hold frequency, radius, geometry, excitation and the entire driven segment fixed in each sequence. Split every other segment uniformly by factors 1, 2, 4 and 8. On the parallel pair also leave the segment opposite the source intact to maintain alignment. Repeat the parallel pair separately with 20 and 40 mm between axes in place of 10 mm. Re-solve at each spacing. These are geometry controls on the same test, outside compatibility scoring.

For a perfect conductor away from a drive, the total electric field just outside the surface must have zero axial and zero circumferential components. [King, Fikioris and Mack, §1.2, Eq. 1.5a](https://assets.cambridge.org/97805214/31071/excerpt/9780521431071_excerpt.pdf#page=4) give the boundary condition. [Burke and Poggio, NEC-2 Part I, §II.1, Eqs. 1–7](https://nec2.org/other/nec2prt1.pdf#page=10) describe the approximation that reduces it to one scalar constraint.

**Prediction.** A straight filament in free space produces electric field only along its axis and radially outward from that axis. Its contribution to the electric field tangent around its own cylinder is identically zero for any distribution of axial current. Its own axial field is constant around each cross section. On the isolated straight dipole we therefore expect no circumferential component. On the other antennas the field from other wires can contribute both a circumferential component and a variation of axial field around the ring. We expect a measurable circumferential residual even on a finer mesh of the paired wires, reduced by increasing separation. This is a finite test. Refining a coupled system can still change currents on every wire.

**Locations.** Sample complete rings at fixed physical coordinates away from the source, tips and corners. For the half-wave dipole and all three Yagi elements use z = 0.127 m. On the bend use z = −0.127 m on tag 1 and x = 0.127 m on tag 2. On both parallel wires use x = 0.127 m. On the doublet use x = 0.2 m on tag 2 and z = 8.21 m on tag 4. Evaluate 32 equally spaced angles at the nominal 1 mm radius, compare with 16 angles, and repeat just outside the nominal surface. Record the root mean square magnitude of each complex tangential component, decomposing the axial component into its complex mean and variation about that mean. The target for each quantity is zero.

**Controls.** Keep three measurements separate.

1. Check how closely the solved coefficients satisfy the assembled linear equations.
2. Hold the solved currents fixed. Independently integrate the electric field of those same axial filaments using the free-space dyadic Green function. Compare at the physical rings and re-evaluate the scalar equations using the historical observer-radius convention at the centers. Increase quadrature order to resolve numerical cancellation. Separate contributions from the target wire and the remaining wires.
3. Track changes across axial meshes, including the shortest segment length divided by wire radius. [NEC-2 Part I, p. 21](https://nec2.org/other/nec2prt1.pdf#page=27) discusses the sensitivity of the thin-wire kernel to this ratio. Report the short segments as stress tests, with no inference of convergence from count alone.

A common current solution gives a check on projection and equation evaluation. Only an independent physical reference could establish the actual impedance or current error. No production changes, new physical model, solver tolerance or acceptance threshold follow from this diagnostic.

## Results

The [56 ring records](evidence/thin-wire.csv) come from 28 solves at 1 V. All field values below are in V/m. The table uses the backend's ordinary near-field projection. The axial columns give the RMS over the circle, including the variation around it. The last four columns give the circumferential RMS. The parallel pair here has 10 mm center spacing.

| Control | Tag | Axial 1× | Axial 8× | Around 1× | Around 2× | Around 4× | Around 8× |
|---|---:|---:|---:|---:|---:|---:|---:|
| Half-wave dipole | 1 | 0.0424 | 0.000277 | 4.6e−14 | 3.0e−14 | 1.8e−13 | 8.7e−13 |
| Bend | 1 | 0.152 | 0.0139 | 1.64 | 1.57 | 1.51 | 1.44 |
| Bend | 2 | 0.154 | 0.0139 | 1.64 | 1.56 | 1.50 | 1.44 |
| Parallel, driven | 1 | 0.0329 | 0.0212 | 403 | 308 | 270 | 251 |
| Parallel, passive | 2 | 0.0174 | 0.00271 | 410 | 314 | 276 | 257 |
| Doublet arm | 2 | 0.0320 | 0.00205 | 0.0142 | 0.0154 | 0.0158 | 0.0157 |
| Doublet feed line | 4 | 1.39e−6 | 1.30e−6 | 0.691 | 0.679 | 0.661 | 0.645 |
| Yagi | 1 | 0.0119 | 0.00663 | 1.26 | 1.16 | 1.09 | 1.04 |
| Yagi, driven | 2 | 0.0306 | 0.00669 | 1.12 | 1.03 | 0.975 | 0.933 |
| Yagi | 3 | 0.0296 | 0.0110 | 1.58 | 1.46 | 1.37 | 1.31 |

The isolated dipole is the positive control for axial refinement and the null control for circumferential field. The doublet is particularly informative. On its line a check of axial field alone misses almost the entire tangential field. On its arm the axial RMS first fell, then rose from 0.00980 to 0.0181 at 4×, then fell again. The circumferential field on that arm actually increased from 1× to 8×. None of these observations establishes the infinite-mesh limit.

**Spacing control.** At 8×, widening the parallel pair from 10 to 20 to 40 mm reduced circumferential RMS on the driven wire from 251 to 61.0 to 15.0 and on the passive wire from 257 to 63.7 to 16.3. The ordering holds at all four resolutions. Widening changes the currents as well as the observation distance. This comparison gives no universal scaling law.

**Short segments.** At 2× the smallest segment length divided by wire radius exceeded 10 on every antenna. At 4× and 8× it dropped below 8 on every antenna except the doublet and reached 2.68 on the Yagi. We treat those cases as stress tests in light of the [historical kernel study](https://nec2.org/other/nec2prt1.pdf#page=27). On the doublet the minimum ratio stayed at 100, yet the circumferential field persisted.

## What can change locally

Write $A$ and $P$ for the complex axial and circumferential fields on one ring and $\langle\cdot\rangle$ for its angular average. By cylindrical symmetry any change to the currents on the straight filament through this ring adds a constant to $A$ and zero to $P$. With the other currents held fixed, the mean square tangential field is therefore bounded below by

$$
\left\langle \left|A-\langle A\rangle\right|^2 \right\rangle
+ \left\langle |P|^2 \right\rangle .
$$

This follows by separating the complex mean from its orthogonal remainder. The same identity holds for the 32 sampled angles. For example, on bend tag 1 the magnitude of the axial mean fell from 0.151 to 0.000706 across the sweep, while the RMS variation around that mean fell only from 0.0159 to 0.0139. The independent projection put the largest own-wire variation below 7.2e−11 and the largest own-wire circumferential RMS below 2.0e−11 over the entire experiment. Other wires account for both measurable effects.

A coupled solve can change the fields from those other wires. This bound therefore identifies what a local change to one straight filament can do **with all other currents fixed**. Treating a large total tangential residual as a request to keep splitting that filament would miss this distinction. Keep the axial mean, variation and circumferential field separate in future mesh experiments.

## How we checked the field evaluation

[The independent integral](thin_wire.py) uses the same solved currents, geometry and historical constants. It directly integrates the operator $(k^2\mathbf{1}+\nabla\nabla)\exp(-jkR)/R$ against each segment's axial current in wavelength units with the NEC electric field prefactor. It uses no backend endpoint formulas or Romberg integrator. For axial observation coordinate $z$, source coordinate $s$ and perpendicular distance $\rho$, the substitution $s=z+\rho\sinh u$ gives $R=\rho\cosh u$. We use Gauss–Legendre integration on panels of width at most 1.5 in $u$. The [unit tests](../../../tests/test_mesh_thin_wire.py) include closed-form endpoint comparisons for isolated constant, sine and cosine currents.

There are two different observation geometries. The physical rings use the actual displacement. For the matrix comparison only, we reproduce the [historical center convention](../../../antsolve/kernels/wire.py) by adding the observer radius squared to $\rho^2$ in the distances and leaving the transverse displacement vector in the numerator unchanged. The center check includes the driven row with its prescribed right-hand side. All physical rings exclude it.

Across all controls the largest relative linear residual $\|Ax-b\|_2/\|b\|_2$ was 7.93e−12 or less. The independent integral at centers differed from the prescribed right-hand side by up to 0.00307 V/m. These measure different operations. The direct integral also lets us check projection of exactly the same currents on the physical rings.

After the initial sweep we repeated only the operator evaluations with the Romberg tolerance changed from 1e−4 to 1e−8. No currents were solved again with that setting. The following values are upper bounds rounded up from the observed maxima in V/m.

| Check against direct integration | Ordinary | Tighter quadrature |
|---|---:|---:|
| Center equations, maximum absolute discrepancy | 3.07e−3 | 2.56e−7 |
| Axial ring projection, maximum RMS discrepancy | 9.67e−5 | 2.09e−9 |
| Circumferential ring projection, maximum RMS discrepancy | 6.61e−8 | 8.09e−11 |

The ordinary center column compares against the right-hand side. The tighter column compares against the reassembled operator times the **original** coefficient vector. The improved agreement isolates a contribution from numerical integration. The discrepancies in circumferential projection are much smaller than the observed violations on the multiwire antennas.

Doubling integration order from 16 to 32 changed the direct components by less than 4.5e−10 V/m at centers and rings. Doubling angular samples from 16 to 32 changed backend component RMS by at most 1.31e−5 V/m. Moving the samples outward by 1 µm and 10 nm changed the projected components by at most 0.0661 and 0.000661 V/m respectively. These maxima describe the sampled fields. They do not bound error in the physical antenna solution.

## Replay

Run from the repository root with CPU PyTorch and NumPy. The CSV has one row per station, spacing and factor. The center diagnostics repeat for each station of the same solve.

~~~sh
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
.venv/bin/python -m unittest tests.test_mesh_thin_wire
.venv/bin/python -m compatibility.validation.mesh.thin_wire > /tmp/thin-wire.csv
~~~
