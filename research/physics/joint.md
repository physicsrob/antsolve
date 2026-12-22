# A dipole, a conducting reflector and a dielectric block

[Results](../../experiments/physics/joint/README.md) ·
[Coupling equations and tests](../../experiments/physics/joint/method.md)

**Research proposal.** Can we predict how much the reflector changes the
detuning caused by the block? The antenna current, the current induced on
the reflector and the polarization of the block must all respond to one
another. We can predict the initial detuning *before* building the
dielectric solver. That gives the joint calculation a falsifiable target.

## One electromagnetic problem

Start with perfect electric conductors (PEC) separated by air from one
homogeneous, isotropic, nonmagnetic solid. Use peak phasors
$e^{j\omega t}$, outgoing $G_i=e^{-jk_i R}/(4\pi R)$,
$k_i^2=\omega^2\mu_0\epsilon_i$ with $\operatorname{Im} k_i\le0$, and
$\epsilon_1=\epsilon_0\epsilon_r-j\sigma/\omega$. Subscript 0 denotes air.
Fix one consistent pair of wave speed and impedance throughout the experiment,
including the [wire reference](../../antsolve/kernels/profile.py#L10).

Let $C$ denote the physical electric current density on **all** the metal.
For an open sheet $C=\mathbf n\times(H^+-H^-)$, with $\mathbf n$
pointing to the plus side. On the dielectric boundary, with normal pointing into air,
define $J=\mathbf n\times H$ and $M=-\mathbf n\times E$. These two equivalent
currents encode the fields of a *solid*, including internal propagation and
loss. Write $F_i(J,M)$ for the outgoing pair $(E,H)$ in infinite medium $i$
from electric and magnetic sources, with
$\nabla\times E=-j\omega\mu_0H-M$ and $\nabla\times H=j\omega\epsilon_i E+J$.

$$
(E,H)_{\rm air}=F_0(C+J,M),\qquad
(E,H)_{\rm solid}=F_1(-J,-M).
$$

In each medium let $S$ integrate a density against $G$, $K=\nabla\times S$
and $TX=j\omega(SX+k^{-2}\nabla S\,\nabla_s\cdot X)$. Away from the
sources the two operators give the full field through

$$
F(J,M)=(-\mu_0 TJ-KM,\ KJ-\epsilon TM).
$$

Integrate the gradient onto the test function, retaining boundary terms
where current crosses the boundary of a piece. For voltage excitation
impose $E_{\rm air,t}=-E_{\rm drive,t}$ on metal.
Use a uniform impressed field $V/L$ over the fixed driven span $L$ and measure the
[mean axial current](../../antsolve/solvers/sinusoidal.py#L69) there. For
external illumination instead add the incident fields in air and set the
drive to zero. Match both tangential fields across the dielectric. The
one-sided jump terms in $K$ cancel in the tangential PMCHWT equations,
leaving principal values. [Yuan et al., §§2–3](https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2003RS002920)
apply this type of coupled electric-field and transmission formulation to
metal on dielectric substrates.

For a driven antenna, put $L_i=\mu_0T_i$ and $N_i=\epsilon_iT_i$.
Testing the negative exterior electric field on metal and the interior
minus exterior fields on the dielectric gives

$$
\begin{bmatrix}
 L_0 & L_0 & K_0 \\
 L_0 & L_0+L_1 & K_0+K_1 \\
 -K_0 & -(K_0+K_1) & N_0+N_1
\end{bmatrix}
\begin{bmatrix}C\\J\\M\end{bmatrix}
=\begin{bmatrix}v\\0\\0\end{bmatrix}.
$$

Each column selects the source surface and each row the receiving
surface, so repeated symbols have different dimensions. The top left
entry itself contains wire–wire, wire–plate, plate–wire and plate–plate
reactions. The tested drive $v$ acts only on the wire.

Test each tangential equation against its real current basis. For reciprocal
media, electric–electric and magnetic–magnetic reactions are transpose
symmetric. Electric–magnetic and magnetic–electric reactions are negative
transposes before impedance scaling. Check both directions independently.
For radiated power, sum the three exterior contributions from $C,J,M$
coherently before taking the squared magnitude. The interior sources
contribute only to the recovered fields in the solid.

## What a thin wire approximates

Represent a straight wire initially by the restricted current
$C=\hat t I(s)/(2\pi a)$ on a tube of radius $a$. This makes the wire a
choice of trial and test space within the same conductor equation. Use the
same current distribution for exciting the block, receiving its field and radiating.
Compare against a triangulated tube, restricting signed edge flows in
[angular modes](../../experiments/bends/sectors.py#L13) and then releasing
them on the same metal. If a real map $P$ lifts reduced coefficients to
edge flows, solve $P^T A P u=P^T b$ for the **whole coupled system**,
with identity on plate and dielectric edges. Recover currents as $Pu$.
This projects both directions of every interaction. Track the change on
each polygon separately from the change in geometry as sides are added.
[Dommisse et al.](https://research.chalmers.se/en/publication/541355)
demonstrate a related surface reduction. Their [wideband study](https://research.chalmers.se/en/publication/552684)
shows why the restricted space must preserve circulating currents with
zero divergence. Use the projection as a reference. A practical solver
can integrate the reduced functions directly.

The largest uncertainty is whether Antsolve's cheaper wire representation
survives that comparison. Its [cylindrical correction](../../antsolve/solvers/integrals/cylinder.py#L1)
is local and electrostatic. Its [radiation calculation](../../antsolve/solvers/kernels.py#L199)
uses line currents. First compare the restricted tube with Antsolve at positive
clearance, then reduce clearance and resolve current around the circumference.
If wire refinement stalls while angular enrichment changes detuning, axial
resolution alone cannot fix it.

Antsolve still uses [magnetic patch tests](../../antsolve/solvers/surfaces.py#L79).
Its [cross-block test](../../tests/test_solver_surface_contact.py#L141)
checks that older equation. Start the proposed conductor calculation from
the [triangular edge-current experiment](../../experiments/bends/rwg.py#L94).
Preserve its [independent power check](../../experiments/bends/test_rwg.py#L159)
for PEC currents. Add curl interactions and complex wavenumbers. Use
[Taylor–Duffy integration](https://arxiv.org/abs/1312.1703) for touching
triangles and separately refine close, disjoint pairs near their closest points.

## A test of all three interactions

1. Take the [half-metre dipole fixture](../../experiments/bends/facets.py#L69).
   Place a 0.5 m square PEC plate centered at $(-0.15,0,0)$ m parallel to
   the $yz$ plane. Mark out an axis-aligned 80 mm cube centered at
   $(-0.075,0.025,0.155)$ m. Leave the cube empty initially.
2. Compute the field per feed ampere $e=E/I_{\rm port}$ throughout that
   volume with and without the plate. Integrate directly from the metal
   currents on independent volume quadrature nodes. For material states
   $a,b$ in cube $D$, integrate $\nabla\cdot(E_a\times H_b-E_b\times H_a)$.
   Outgoing terms cancel at infinity. On the metal boundary, the normal
   points out of the air into the metal. The driven span contributes
   $V_b I_a-V_a I_b$. Thus, for a fixed port and permeability,

   $$
   \begin{aligned}
   Z_b-Z_a&=-j\omega(\epsilon_b-\epsilon_a)\int_D e_a\cdot e_b\,dV,\\
   \left.\frac{d Z}{d\epsilon_r}\right|_{1}
   &=-j\omega\epsilon_0\int_D e_{\rm air}\cdot e_{\rm air}\,dV .
   \end{aligned}
   $$

   This specializes [Pávó et al., Eq. 10](https://real.mtak.hu/85341/1/Efficient_Perturbation_Method_for_Computing_Two_Port_Parameter_Changes_u.pdf#page=2)
   to one port. The slope assumes zero conductivity. Take the dot product
   without conjugation.
3. First check dielectric spheres against the Mie series. Then insert the
   cube and differentiate the coupled solve at unit relative permittivity
   on fixed meshes. Keep the transparent interface active. Its scattered
   field must vanish under refinement although $J,M$ can remain finite.
   Compare the **difference of complex slopes** with and without the plate
   against step 2. Proposed target is 1% with combined refinement spread
   below 0.3% of that difference. An unresolved difference is inconclusive.
   The [protocol](first-experiment.md) adds a translation check.
4. Repeat the finite-change identity at $\epsilon_r=2$, then add loss.
   Check $\operatorname{Re}(VI^*)/2=P_{\rm rad}+\sigma\int_D |E|^2dV/2$
   by independent sphere and volume quadrature. Compare absorbed power to
   inward flux around the cube. Verify position gradients by displacing it
   on fresh meshes. The initial slope cannot test repeated polarization
   inside the block, which first contributes at second order in contrast.

## Limits and alternatives

The empty-cube prediction is moderate effort. The full calculation is hard.
With one [RWG function](https://doi.org/10.1109/TAP.1982.1142818)
per interior edge per current, each dielectric edge adds two unknowns to a
dense system. Monitor
[conditioning and junction constraints](https://agupubs.onlinelibrary.wiley.com/doi/10.1029/2004RS003169).
Closed metal needs a separate interior-resonance check. A weld needs shared
current flux around a finite attachment. Metal touching dielectric changes
the interface equations. Neither contact follows from shrinking the air gap.

For continuously varying permittivity, use [volume–surface equations](https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2006RS003584)
with electric flux density inside and polarization current
$j\omega(\epsilon-\epsilon_0)E$ driving the same exterior conductor problem.
This costs interior cells but provides an independent route if thin gaps or
high contrast defeat the boundary formulation. The later
[volume experiment](../../experiments/physics/joint/method.md#represent-the-solid-by-its-volume)
uses the internal electric field as its unknown so that the derivative
remains available even in air.
