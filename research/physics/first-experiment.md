# Predict the cube's effect before solving for it

**[Results and sensitivity checks](../../experiments/physics/joint/README.md)**
· [Reference in air](../../experiments/physics/plate/README.md)

**Original protocol.** A dipole is near a conducting
reflector. How much does the reflector change the detuning caused by a
small dielectric block? How does that change if we slide the block toward
the wire? Both answers, to first order in dielectric contrast, follow
from fields in empty air. This gives the [joint calculation](joint.md) a
test independent of how it represents a dielectric.

## Fix the experiment

Start with the [straight cylinder reference](../../experiments/galerkin/reference.md#scope).
Keep its frequency of 299.792458 MHz, wave speed of 299.8 Mm/s and impedance
of 376.73 Ω so we can reuse the reference. Use $e^{j\omega t}$ and
$\omega\epsilon_0=k/\eta_0$ with those same constants.

| Object | Geometry in metres |
| --- | --- |
| Open-ended, perfectly conducting tube | Radius 0.001 along the $z$ axis from $-0.25$ to $+0.25$. Apply a uniform 1 V peak rise along $+z$ over the central $0.5/21$ m of uninterrupted metal. |
| Optional perfectly conducting plate | Square of side 0.5, centered at $(-0.15,0,0)$, parallel to the $yz$ plane. |
| Test volume $D$ | Axis-aligned cube of side 0.08, centered at $(-0.075,0.025,0.155)$. Initially filled with air. |

The nearest face is 34 mm from the wire surface and 35 mm from the plate.
No object touches another. Keep the port span fixed as the mesh changes.

## Two predictions from the same fields

For each metal configuration $p$ (0 without the plate, 1 with it), compute the
electric field per complex [feed ampere](../../antsolve/design/solver.py#L208)
$e_p=E_p/I_p$ with air in $D$. Put $g_p=e_p\cdot e_p$ **without conjugation**.
For a lossless block with $\chi=\epsilon_r-1$, the [reciprocity identity
of Pávó et al., Eq. 10](https://real.mtak.hu/85341/1/Efficient_Perturbation_Method_for_Computing_Two_Port_Parameter_Changes_u.pdf#page=2)
gives the complex slope in ohms

$$
S_p=\left.\partial_\chi Z_p\right|_0
=-j\omega\epsilon_0\int_D g_p\,dV.
$$

At zero contrast, moving the cube has no effect on impedance. To test a
nonzero geometry sensitivity, differentiate the **material slope** with
respect to the cube center $x_c$. The unloaded field is fixed in space.
Only the integration bounds move. The two opposing faces give an independent
prediction in ohms per metre,

$$
T_p=\partial_{x_c} S_p
=-j\omega\epsilon_0\left(\int_{x_+}g_p\,dA-\int_{x_-}g_p\,dA\right).
$$

This face formula applies at zero contrast. A finite dielectric changes the
field and introduces a discontinuity in its normal component. Reserve
translation along $z$ for a separate prediction after fixing the method.

## How to disprove a candidate

1. **Establish the reference.** Start without the plate. Integrate from
   [wire currents](../../experiments/galerkin/flux.py#L50) and separately
   from the resolved tube. For the plate case use an independently refined
   [triangle solution](../../experiments/bends/rwg.py#L138) for both pieces
   of metal, after the [disk check](conducting-surfaces.md). Integrate the
   full near field from the currents and charge at independent sample
   points. The existing [wire exterior projector](../../antsolve/kernels/exterior.py#L102)
   omits sheet currents. Vary cross-section geometry separately from
   current resolution, as in the [polygon study](../../experiments/bends/radius.md).
2. **Test the new coupling.** Differentiate the coupled impedance on fixed
   meshes. Keep the block in the problem even at zero contrast. Check
   $T_p$ also by displacing the cube by ±1 mm and differencing the
   material slopes with successively halved steps. Report both complex
   slopes and the differences $S_1-S_0$ and $T_1-T_0$. Disable plate–solid
   exchange as a negative control. If the test cannot distinguish that
   omission, it cannot validate that interaction.
3. **Decide.** Proposed targets are 1% for the material slope difference
   and 3% for the translation slope difference. Sum changes under independent
   refinement of metal, dielectric, field integration and differencing.
   Require this spread to be below 0.3% and 1% of the respective reference
   differences. If a difference is within ten spreads of zero, report
   absolute errors and call it unresolved. Check individual slopes too,
   since a shared bias could cancel.

This test cannot establish multiple scattering inside a finite-contrast
body. Follow with a [sphere and the published cube](dielectric-boundaries.md),
then check absorption against both inward flux and the independent
[volume loss integral](dielectric-volumes.md). Keep the uncertainty from
the [feed model](feeds.md) separate.
