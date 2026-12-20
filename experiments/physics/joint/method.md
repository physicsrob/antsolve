# Testing the mutual interactions

[Results](README.md) · [Original experiment](../../../research/physics/first-experiment.md) ·
[Derivation of the coupled equations](../../../research/physics/joint.md)

## One driven system

Use peak $e^{j\omega t}$ phasors, $k=6.283185308f_{\rm MHz}/299.8$
in radians per metre and $\eta=376.73$ Ω. Define $\chi=\epsilon_r-1$,
including any conductivity as $-j\sigma\eta/k$. The 1 V source and
the current measurement have the same real testing vector $v$.
With metal currents $i$, the feed impedance in ohms is $Z=1/(v^Ti)$.

The [wire and plate calculation](../reflector/README.md) supplies their
joint impedance matrix $A$, including both mutual blocks, and electric
and magnetic field maps. The baseline has 50 wire coefficients and
736 interior sheet edges on a graded $16\times16$ grid. The alternative
[all-triangle system](../plate/README.md) has 1,860 tube and 736 plate
edges. When restricting the angular currents on the tube with a real
matrix $P$, replace $A,v$ by $P^T A P,P^T v$, recover the full currents
$Pu$ before computing fields, and return $P^T$ times the scattered
voltage. Leave the plate unrestricted.

[The coupled solve](coupling.py) iterates $A i = v+f(i)$ from $i_0=A^{-1}v$,
where $f$ is the field scattered by the entire block tested on the metal.
Each evaluation includes all internal scattering. Factor the metal
block once. Require relative current change at most $5\times10^{-11}$
and relative equation residual below $5\times10^{-9}$, or raise after
32 steps. The iteration assumes sufficiently weak feedback between
objects. Near a resonance, replace it with a full block solve or a
preconditioned iterative method and retest the derivatives.

At convergence, reciprocity gives $\Delta Z=-Z Z_0 i_0^T f(i)$. Each
loaded table includes the discrepancy from direct impedance subtraction
in `reaction_error_ohm`. The `frozen` control evaluates
$-Z_0^2 i_0^T f(i_0)$, which retains multiple scattering inside the solid
and suppresses changes in the current on the metal.

### Represent the solid by its volume

For a voxel volume $h^3$ set $\alpha=jk h^3/\eta$. Let $B$ return the
voxel-average incident electric field per metal coefficient and let $G$
be the [tested dyadic response](../volume/method.md) to $\chi E$.
With $D$ the diagonal matrix of contrasts repeated for three components,

$$
\begin{bmatrix}
A&-\alpha B^T D\\
-B&I-GD
\end{bmatrix}
\begin{bmatrix}i\\E\end{bmatrix}
=\begin{bmatrix}v\\0\end{bmatrix}.
$$

The off-diagonal signs reflect an electric field driving the receiving
current. The reverse reaction uses the electric **current moment**
$q=\alpha D E$ in ampere metres, giving $f=B^Tq$. The volume solver uses
FFT convolution and GMRES at relative tolerance $10^{-12}$. In air the
lower equation reduces to $E=B i$. The unknown and its sensitivity survive.

For scalar cells, [reciprocity](https://real.mtak.hu/85341/1/Efficient_Perturbation_Method_for_Computing_Two_Port_Parameter_Changes_u.pdf#page=2)
gives two inexpensive derivatives of the fully coupled result,

$$
\partial_{\chi_l} Z=-\alpha Z^2 E_l\cdot E_l,\qquad
\partial_x Z=-2Z^2 q^T(\partial_x B)i .
$$

The block translates rigidly so its self-interaction stays fixed. Both
directions of the mutual interaction contribute. Sum the cell derivatives
for a uniform increase. For loss defined as $-\operatorname{Im}\chi_l$,
multiply the complex derivative by $-j$. All of these reactions use an
ordinary transpose. Power uses complex conjugation.

### Represent the solid by its boundary

[PMCHWT](../boundary/README.md) solves for edge currents $u=(J,M/\eta)$.
Stack the metal fields tested on the dielectric as $C=(C_E,C_{\eta H})$.
For boundary matrix $L$ and $R=\operatorname{diag}(-I,+I)$, solve
$Lu=C i$ and return $f=-C^T R u$. The matrix $RL$ is complex symmetric.
The position derivative is $2Z^2 u^T R(\partial_x C)i$ and the material
derivative is $-Z^2 u^T R(\partial_\chi L)u$. [transmission.py](transmission.py)
keeps this sign difference explicit. It retains the interface at unity
permittivity and uses the **raw** field in every result.

The [sphere matrix study](../sphere_matrix/README.md) checks the entire
return matrix on the same sinusoidal wire tests against Mie scattering
and also evaluates the scattered fields directly on the wire. A port
measurement alone can hide errors in this matrix.

### Separate smooth exterior fields from singular integrals

The metal field is smooth within a closed box of side 84 mm centered at
the nominal cube location. [interpolate.py](interpolate.py) samples the
linear map on tensor Chebyshev nodes. A voxel average is the difference
of a polynomial primitive at its endpoints divided by the voxel width.
Its translation derivative uses the polynomial itself at the two ends.
The code applies these small one-dimensional maps in succession, then
uses their exact transpose on the return path. Boundary currents use point
interpolation and its transpose. The internal dielectric operators and
all metal self terms retain their own singular integration.

The box permits up to 2 mm movement either way. The ±10 mm sweep uses a
102 mm box with 12 nodes per axis. No interpolation extends through metal.
This construction is specific to objects with clearance. Small gaps can
require local partitions and higher orders. Both models share field
sampling, so matching their answers cannot by itself validate the map.

## Which comparisons are independent?

* [Air](air.py) evaluates the exact first variation of the voxel equations
  on $32^3$ cells, with 10 interpolation nodes per axis. In a separate
  calculation the plate study directly integrates the fields from a
  triangular metal model at Gauss points and uses opposing faces for
  the position derivative. [comparison.csv](comparison.csv) adds
  absolute changes for each refinement in both studies before dividing
  by the magnitude of the reference **difference**. Candidate variations
  double the wire subdivision, raise the plate grid to 20, assembly order
  to 16, mutual order to 8, field order to 10, interpolation to 12 and
  the voxel grid to 64. The $x$ spread includes the last halving and
  closing error of the [displacement check](translation.csv).
* [Automatic differentiation](automatic.py) builds the full volume and
  metal matrix in complex128, integrates Lagrange functions at moving
  Gauss nodes, and differentiates `torch.linalg.solve` and the measured
  impedance. Compare with the partitioned iterative solve at tighter
  tolerance. On 205 metal unknowns and 192 electric-field components
  the largest absolute discrepancy divided by $\max(1,|{\rm reference}|)$
  over 23 complex values was $4.5\times10^{-12}$. This includes three
  mixed derivatives in air. The metal and voxel self operators are shared.
* [Fresh displacement](finite-difference.csv) at $\epsilon_r=2$ uses
  the same 205-coefficient metal system. The volume model resamples its
  field box at every position. The boundary calculation rebuilds all
  triangles and integrates directly from the metal at its surface nodes.
  At steps 1, 0.5 and 0.25 mm the volume derivative errors were 0.055%,
  0.014% and 0.0034%. Boundary errors were 0.062%, 0.019% and 0.0082%.
  The two methods here use intentionally different coarse meshes.
* [Internal fields](reaction.csv) offer a check on the return voltage.
  For one feed ampere use the independently sampled bare field $e_0$
  and the field $e$ recovered **inside** the block from its boundary.
  At $\epsilon_r=2$ integrate $-j(k/\eta)e_0\cdot e$ for the change and
  $-j(k/\eta)e\cdot e$ for the slope. At $8\times8$ cells per face and
  $12^3$ Gauss points these differ from the boundary reactions by 0.067%
  and 0.044%. At $8^3$ points the discrepancies are 0.015% and 0.050%.
  Interior integration still contributes to uncertainty.
* [Power](power.py) integrates the coherent total far field, including
  interference. [audit.py](audit.py) separately measures inward
  $\frac12\operatorname{Re}(E\times H^*)$ on cubes of half-width 51
  and 54 mm. These faces lie outside the dielectric and exclude the metal.
  We also integrate $\sigma|E|^2/2$ over the solid. For the boundary
  method $P_{\rm loss}$ in the loaded tables means extinction work
  minus scattering. The audit compares that difference with both
  the Joule integral and flux. [energy.csv](energy.csv) reports the
  residual incident power, without subtracting it from the measured
  inward power. A column deliberately leaves out the plate's field.
  On the $8^3$ volume grid the lossless cube then appears to absorb
  1.43 µW. With both fields included, the residual is 37 pW.

## Vary the material inside

[graded.py](graded.py) uses the same antenna and cube with 205 metal
coefficients. Normalize coordinates by cube side length relative to the
center so each ranges from $-1/2$ to $+1/2$. At each cell center set
$\epsilon_r=2+x-0.2j(1+0.6y)$. Replace $x$ by $-x$ to reverse the
real permittivity gradient while preserving the mean and loss distribution.

On $4^3$ cells, all 128 real parameter derivatives of complex impedance
agree with PyTorch within $1.2\times10^{-12}$ of the largest magnitude.
On $12^3$ cells the 3,456 derivatives predict a combined material
perturbation in the direction $1+0.7x+0.5z-0.3j(1-0.2y)$ to
$6.2\times10^{-10}$ relative versus a centered difference of step $10^{-4}$.
Changing the grid from 8 to 12 cells across still moves that slope by about
0.29%. [The data](graded.csv) support gradient calculation on a fixed
material grid. They give no rule for moving a sharp interface through it.

## Run the study

Use a checkout with Python, NumPy, SciPy, CPU PyTorch and a C++17 compiler
with OpenMP. Only the plot needs Matplotlib. The first command after
the environment settings runs twelve focused checks. The remaining
commands regenerate individual tables in this directory. Run only the
parts you need. The larger boundary calculations used roughly 1.2 GiB
peak memory on the development host.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m unittest experiments.physics.joint.test_transfer experiments.physics.joint.test_joint

python -m experiments.physics.joint.air
python -m experiments.physics.joint.air --assess
python -m experiments.physics.joint.automatic
python -m experiments.physics.joint.graded
python -m experiments.physics.joint.loaded volume
python -m experiments.physics.joint.loaded boundary
python -m experiments.physics.joint.loaded conductor
python -m experiments.physics.joint.audit
python -m experiments.physics.joint.motion reaction
python -m experiments.physics.joint.motion finite-difference
python -m experiments.physics.joint.motion motion
python -m experiments.physics.joint.receive --small
python -m experiments.physics.joint.receive
python -m experiments.physics.joint.figure
~~~

[loaded.py](loaded.py) uses `clear` for $\epsilon_r=2$, `loss` for
$2-0.2j$ and `higher` for $4-0.2j$. In these tables `dZ` is the complex
impedance change from air and `dz` is the translation derivative along $z$.
Each has separate `_re` and `_im` columns. All positions are in metres
unless the column specifies millimetres.
