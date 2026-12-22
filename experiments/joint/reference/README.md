# Test a position without a dielectric boundary mesh

The [protocol](protocol.md) specifies the nominal and reserved lossy cases
and the lossless placement test. We use the position selected by Antsolve
unchanged. Only the physical geometry, material and feed need to cross
between the design and its check.

## The lossless design

**The selected position passes the independent check.** With the cube
6.548 mm closer to the dipole, the volume calculation predicts an
additional $1.0288+j4.4777$ Ω. The reactance falls 0.0223 Ω short of
the target, inside the specified ±0.05 Ω band.

| Volume reference | Added reactance (Ω) | Change from fine (Ω) |
| --- | ---: | ---: |
| [Fine](design-fine.csv) | 4.477696 | — |
| [Metal control](design-metal.csv) | 4.476752 | −0.000944 |
| [Voxel control](design-fine.csv) | 4.474461 | −0.003235 |
| [Sampling control](design-sample.csv) | 4.477696 | +0.00000034 |

The largest individual movement was 0.003235 Ω, below the independent
refinement limit of 0.02 Ω. The discrepancy from the goal is larger
than these changes. This is a check of the position selected in one
discrete model using a different model, with no second optimization.

## Two lossy placements

**About the same heating and almost opposite changes in the horizontal
polarization.** Checking only impedance and total power would miss how
much the cube's position changes the radiated field. The table gives the
[fine predictions](fine.csv) for a 1 V peak drive. The phase origin and
polarizations are fixed in both cases. The impedance in air is
39.7628 + j91.7775 Ω.

| Quantity | Nominal | Reserved |
| --- | ---: | ---: |
| Added impedance (Ω) | 1.5497 + j3.6328 | 1.5745 + j3.5902 |
| Added $F_p$ (mV) | −5.161 + j7.770 | 1.625 + j6.863 |
| Added $F_q$ (mV) | 3.543 + j1.451 | −6.330 − j0.267 |
| Impedance slope toward wire (Ω/mm) | 0.0231 + j0.0903 | 0.0229 + j0.0877 |
| Impedance slope per unit real permittivity (Ω) | 0.5380 + j2.9720 | 0.5689 + j3.0109 |
| Accepted (mW) | 1.91087 | 1.91310 |
| Radiated (mW) | 1.88266 | 1.88442 |
| Heat (µW) | 28.211 | 28.677 |

The fine grid uses 3,020 signed edge currents, 13,824 cubic cells and
41,472 complex internal field components. Commit `75dea59` recorded
the reference predictions after the protocol in `84f6cc9`.

## What is independent?

The unknown inside the cube is the mean **electric field in each cell**.
Its discontinuity at the cube surface follows from the material contrast.
The volume kernel includes the field of a cell on itself. The bare and
loaded solutions share an identical driven conductor mesh within each
run. Precomputed sweep tables and the installed surface solver play no
part in the volume calculation.

The [metal calculation](../../physics/plate/model.py) resolves tangential
current around the open tube and across the sheet using the earlier
triangle code. It shares the conductor equation, feed definition and
some integration techniques with Antsolve. This is a separate check of
dielectric physics, coupling, differentiation and assembly. It cannot
resolve a bias common to both conductor descriptions.

## Eliminate the metal before solving

Let $Z$ be the metal matrix with real drive vector $v$ for 1 V peak.
Let $B$ map metal coefficients to cell-mean electric fields in V/m,
$G$ be the [volume dyadic](../../physics/volume/vie.py), and $m$ denote
all electric current moments in A m. Use
$\chi=\epsilon_r-1$, $\alpha=jk\Delta V/\eta$. The equations are

$$
Zi=v+B^T m,\qquad
E=B i+G\chi E,\qquad m=\alpha\chi E .
$$

Eliminating $i$ gives the only iterative system. A cached metal
factorization supplies the response to the returning field.

$$
L E=B Z^{-1}v,\qquad
L=1-\chi\left(G+\alpha B Z^{-1} B^T\right).
$$

[volume.py](volume.py) applies $G$ by zero-padded FFT convolution and
solves by GMRES. [Tensor interpolation](../../physics/joint/interpolate.py)
separates the sampling of metal fields from averaging in translated
cells. Use the **ordinary transpose** for the return. Each placement
gets a fresh 84 mm interpolation box centered on the cube.

For translation along $x$, write $B'=\partial_x B$. Both the internal
dyadic and the metal matrix are invariant to motion. For a change in
real permittivity $u=\mathrm{Re}\,\epsilon_r$, keep the imaginary part
fixed. The two derivative solves use the same $L$.

$$
L E_x=B'i+B Z^{-1}(B')^T m,\qquad
L E_u=G E+\alpha B Z^{-1} B^T E .
$$

Recover both derivatives of $i$ and $m$. The impedance is $1/(v^T i)$.
To differentiate the field, radiate the differentiated currents and
include $jk\hat n_x F_\mathrm{cube}$ for translation of the emitting
cells. The squared norm of the full field integrated over the sphere
gives radiated power after division by $2\eta$. Dissipation uses the
volume field directly,

$$
P_\mathrm{heat}=-\tfrac12 \mathrm{Im}\,\alpha\,
\mathrm{Im}\,\chi\sum_\ell |E_\ell|^2.
$$

Every solve checks its residual and the two impedance derivatives
against unconjugated reactions. The [small live tests](test_volume.py)
also remove the contrast, compare a different order of elimination,
and halve the central perturbations of both parameters.

## Mesh checks

All grids use 52 axial intervals and full edge currents on both pieces
of metal. No angular reduction is imposed. The sheet is divided into
rectangles with edge grading along both coordinate axes, each split into
two triangles. The observation points for sampling the metal fields lie
inside the interpolation box. The cell dyadics use eighth-order Gaussian
rules and the metal self terms use order 12.

| Row | Tube sides | Plate divisions | Cube divisions | Chebyshev nodes per axis | Metal field order |
| --- | ---: | ---: | ---: | ---: | ---: |
| fine | 12 | 20 | 24 | 10 | 8 |
| metal | 8 | 16 | 24 | 10 | 8 |
| voxel | 12 | 20 | 16 | 10 | 8 |
| sample | 12 | 20 | 24 | 9 | 7 |

The tube radius is measured to polygon vertices. Changing its polygon
also changes the geometry. The metal check varies that polygon together
with the plate. The [separate plate study](../../physics/plate/README.md)
isolates axial, circumferential and sheet changes for the nominal air
slope. Among [metal](metal.csv), [voxel](fine.csv) and [sampling](sample.csv)
controls, every last change in the lossy cases was below half its
comparison limit. The largest was 0.3374% for heat at the nominal
position under metal refinement. The controls test local mesh
sensitivity. They cannot bound the remaining bias.

The CSV columns use SI units. `air_` gives the unloaded values and
`d` gives loaded minus unloaded. The `dx_` slopes are per metre
of increasing $x$, and `deps_` denotes change per unit increase in
real relative permittivity. Suffixes `P` and `Q` select the two
polarizations of the complex far field.

## Reproduction

Use the repository root, Python with NumPy, SciPy, CPU PyTorch, and
a C++17 compiler with OpenMP. The first command runs only the two small
test suites. The numerical runs write new tables under `.build`. The
last check only needs the Python standard library.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m unittest experiments.joint.reference.test_check experiments.joint.reference.test_volume
out=.build/joint-reference
python -m experiments.joint.reference.study all "$out"
python -m experiments.joint.reference.check --folder "$out"
~~~

For the lossless check use the position committed in `575ef49`.
The full displacement below identifies the frozen design. It implies
no corresponding mechanical tolerance. In a new process, rebuild both
metal grids and both voxel grids. The fine metal factorization is
shared by the sampling and voxel controls in this process.

~~~sh
shift_mm=6.547989131605885
python -m experiments.joint.reference.study all "$out" --design-mm "$shift_mm"
python -m experiments.joint.reference.check --folder "$out" --design-mm "$shift_mm"
~~~
