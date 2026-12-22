# A wire beside a solid whose permittivity varies inside

[Volume tests](../../experiments/physics/volume/README.md) ·
[Layered sphere](../../experiments/physics/layers/README.md) ·
[Graded material](../../experiments/physics/joint/method.md#vary-the-material-inside)

**When to use a volume model.** A single homogeneous cube favors a boundary
solve. Now let the cube vary continuously from low permittivity on one side
to high permittivity on the other. An optimizer could adjust hundreds of
local material values while the outer shape stays fixed. A volume integral
equation (VIE) keeps the same mesh and free-space interactions throughout
that search. Only material coefficients change.

[Saeedfar, Sato and Sawaya](https://doi.org/10.1093/ietcom/e91-b.3.963)
compared a coupled line and volume calculation with a time-domain solver
and dipole impedance measurements near a box of water. The proposal below
adapts the [coupled current formulation](https://pmc.ncbi.nlm.nih.gov/articles/PMC9875343/)
to Antsolve's wires.

## One reciprocal interaction, two directions

Start in free space with an unloaded, perfectly conducting dipole and a
separate nonmagnetic block. For peak phasors varying as $e^{j\omega t}$,
represent the material by the equivalent volume current $\mathbf J=Y\mathbf E$
in the **total** field. Take $Y=\sigma+j\omega\epsilon_0(\epsilon_r-1)$
in S/m, with real relative permittivity and all loss in $\sigma\geq0$.
Use $\omega\epsilon_0=k_0/\eta_0$ consistently with the [wire constants](../../antsolve/kernels/profile.py#L10).

Use three constant vector functions per voxel. With wire amplitudes $i$,
volume coefficients $q$ and applied voltages $v$ in the wire basis, solve

$$
A i - B^T q = v,\qquad
M q = Y(B i + K q).
$$

Keep [Antsolve's wire block and feed projection](../../antsolve/solvers/kernels.py#L520)
for $A,v$. $M$ contains voxel volumes and $Y$ acts per voxel. $B$ integrates
each wire basis field over each voxel in SI units. $K$ tests the volume
current's electric field the same way. Real basis functions and reciprocal
free space give the ordinary transpose for the reverse reaction **before**
material weighting. This form stays regular at $Y=0$. Keep those cells
when differentiating. Include both currents coherently in [all field projections](../../antsolve/solvers/kernels.py#L183),
including the exterior fields used for local power. Today the
[design adapter](../../antsolve/solvers/design.py#L150) only retains loss
when a wire load is present. Account for dielectric loss separately.

The hardest integral is $K$ for coincident and adjacent cells. Use the
[Galerkin reduction to face integrals](https://arxiv.org/pdf/1902.02196#page=6),
retaining charge from jumps of normal current at every material boundary.
Check the self term independently using a [matched exclusion and local depolarization term](https://www.govinfo.gov/content/pkg/GOVPUB-C13-161208052e5bfd6c9bceec3cf0380715/pdf/GOVPUB-C13-161208052e5bfd6c9bceec3cf0380715.pdf#page=7).
Adding that correction twice would change the material response.

## A test before building the volume solver

Set $\epsilon_r=1+t f(\mathbf r)$ with zero loss. At $t=0$ the change in
field multiplies zero contrast, so $d\mathbf J/dt=j\omega\epsilon_0 f\mathbf E_0$
uses only the bare wire's field. Applying
[induced EMF reciprocity](https://nvlpubs.nist.gov/nistpubs/Legacy/IR/nistir5096.pdf#page=13)
gives the following slope at fixed feed current $I_0$ and fixed source span.

$$
\left.\frac{d Z_\mathrm{in}}{dt}\right|_0 =
-\frac{j\omega\epsilon_0}{I_0^2}
\int_V f(\mathbf r)\,\mathbf E_0\cdot\mathbf E_0\,dV .
$$

There is **no conjugation**. Compare the real and imaginary slopes from autograd
against [independent field quadrature](../../experiments/galerkin/flux.py#L50)
with $f=1$, then a linear ramp across the block. Stop if the difference
persists under separate wire and voxel refinement. This tests both coupling
directions but is blind to $K$.

For finite contrast test $K$ against Mie scattering and absorption by a
lossy sphere. Compare the loaded minus bare impedance against
[Ilić et al., Fig. 6](https://www.engr.colostate.edu/~notaros/Papers/2009_Higher%20order%20hybrid%20FEM-MoM.pdf#page=6)
with the source model uncertainty recorded. Then check the layered sphere
and helical dipole in Figs. 8–10. For the lossy block, extend the
[local flux test](../../tests/test_solver_flux.py#L38) to require
[$\tfrac12\int_V\sigma|\mathbf E|^2\,dV$](https://arxiv.org/abs/1406.7260)
to agree with net inward flux around the block and accepted power minus
independently integrated radiation. A persistent discrepancy rules out the
model even if the impedance agrees.

## Cost and fallback

Difficulty is high. One dense complex128 matrix for $16^3$ voxels already
costs 2.25 GiB before wires, factors or gradients. Extend the
[allocation checks](../../antsolve/solvers/resources.py#L17). Use small dense
cases as references, then [FFT convolution](https://arxiv.org/abs/1902.02196)
for $K$ and iterative solves.
Track residuals of both forward and adjoint systems near high-contrast
resonances. Check material slopes again as tolerances tighten. Move the grid
rigidly with the solid to avoid discontinuous occupancy changes.

If a narrow gap or curved interface forces excessive uniform refinement,
try [hybrid FEM–MoM](https://cecas.clemson.edu/cvel/pdf/EMCT97-304.pdf).
Locally refined edge elements give a sparse interior system coupled through
tangential fields to the radiating exterior. This adds interface and
preconditioning work. Wires touching or entering the block require separate
validation of the conductor model in either approach.
