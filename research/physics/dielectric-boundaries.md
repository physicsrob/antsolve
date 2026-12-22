# A wire beside a solid dielectric

[Boundary tests](../../experiments/physics/boundary/README.md) ·
[Sphere reaction](../../experiments/physics/sphere_matrix/README.md) ·
[Published cube comparison](../../experiments/physics/ilic/README.md)

**Proposed first result.** Predict the complex change in dipole input impedance as a dielectric cube moves toward the wire. Start in free space with a single homogeneous, isotropic, nonmagnetic body, a positive air gap and a perfectly conducting wire. The most revealing first check needs only the bare antenna's field.

## An independent prediction before building the solver

Let $V$ be the future cube volume, $\epsilon_b$ the background permittivity, and $\epsilon_r$ the ratio of the cube's permittivity to $\epsilon_b$. Normalize the bare electric field by the complex feed current, $\mathbf e_0=\mathbf E_0/I_0$. Taking the single-port limit of [Pávó et al., Eq. 10](https://real.mtak.hu/85341/1/Efficient_Perturbation_Method_for_Computing_Two_Port_Parameter_Changes_u.pdf#page=2) with [our phasor convention](../../experiments/galerkin/reference.md) gives

$$
\left.\frac{\partial Z_\mathrm{in}}{\partial\epsilon_r}\right|_1
=-j\omega\epsilon_b\int_V \mathbf e_0\cdot\mathbf e_0\,dV .
$$

This is an unconjugated product. Independently integrate it over the cube. As contrast vanishes, the impedance must recover the bare value **and** its slope must approach this prediction. Bypassing the object at unity contrast can silently destroy that gradient. At finite contrast the exact impedance change uses one bare field and one loaded field, each normalized by its own feed current, and the factor $\epsilon_r-1$.

## Coupled boundary equations

[Antsolve's wire matrix and feed projection](../../antsolve/solvers/kernels.py#L520) supply $W$ and $v$. Today's [patch rows](../../antsolve/solvers/surfaces.py#L79) test a magnetic field on a conductor. A dielectric requires continuity of both tangential fields. With outward normal $\mathbf n$, represent their traces by equivalent currents $\mathbf J=\mathbf n\times\mathbf H$ and $\mathbf M=-\mathbf n\times\mathbf E$. Expand both in oriented triangular edge functions, following the [existing RWG experiment](../../experiments/bends/rwg.py#L94), and require a watertight surface.

Use tangential PMCHWT testing. Outside, add the fields radiated by these currents to the wire fields. Inside, radiate the opposite currents in the dielectric medium alone. Use outgoing $e^{-jkr}$ waves with $\operatorname{Im} k\le0$. Match the limiting tangential fields, retaining the principal values as the jump terms cancel. [Nazari et al., §2](https://ietresearch.onlinelibrary.wiley.com/doi/10.1049/mia2.12340) use the conjugate time convention.

For wire coefficients $i$ and boundary coefficients $q$, solve $Wi+Bq=v$ and $Ci+Dq=0$. Project the wire's electric and magnetic fields onto the surface in $C$, and the scattered electric field onto the same sinusoidal wire tests in $B$. Use the same radius averaging in both directions. Check these independently in SI units as in the [mixed block tests](../../tests/test_solver_surface_contact.py#L140).

A rigid translation at fixed frequency and material preserves the dielectric matrix $D$. Reuse its factorization to form the wire correction $-BD^{-1}C$ by solves. Differentiate both coupling blocks with fixed mesh connectivity and quadrature choices. A change in permittivity also requires differentiating $D$.

## What could defeat this approach

**High difficulty.** The [triangle experiment](../../experiments/bends/triangles.md#how-the-triangle-operator-is-checked) covers electric reactions. Add curl integrals for touching panels using [Taylor–Duffy reductions](https://arxiv.org/abs/1312.1703). Refine separately at sharp edges and beneath the wire. A shrinking gap may also excite currents around the wire circumference. Contact and embedded wires need further physics.

PMCHWT can be poorly conditioned. Compare modified normal Müller testing on smooth bodies and repeat on cubes, where edge accuracy can suffer [according to Ylä-Oijala et al., §§6–7](https://agupubs.onlinelibrary.wiley.com/doi/10.1029/2004RS003169). Check interior fields near high-contrast resonances. Even 20 × 20 squares per face split into triangles yield 14,400 boundary unknowns and 3.32 GB for one dense complex128 matrix before factorization.

## Tests that decide

1. Integrate the scattering part of [Mason's sphere Green function, Ch. II](https://ntrs.nasa.gov/api/citations/19730012451/downloads/19730012451.pdf#page=12) over identical wire sources and tests. Use [Majic and Le Ru's stabilized multipoles](https://doi.org/10.1364/AO.379694) at small gaps. Compare the complex correction matrix for radial and tangential placements. Reject persistent disagreement after independent multipole, mesh and quadrature refinement.
2. Reproduce [Ilić et al., Fig. 6](https://www.engr.colostate.edu/~notaros/Papers/2009_Higher%20order%20hybrid%20FEM-MoM.pdf#page=6). A 1 m dipole of 1 mm diameter lies parallel to and centered 1 cm from a 1 m cube face, $\epsilon_r=2$. Compare loaded and bare impedance curves. The authors compare two numerical methods and specify a lumped generator without a physical gap width. Report feed-width sensitivity and plot-reading uncertainty.
3. Compare fixed-mesh position gradients with centered differences under refinement. For passive material require accepted power to equal integrated far-field power plus independently evaluated inward flux through a surface enclosing only the body, within integration and discretization uncertainty.
