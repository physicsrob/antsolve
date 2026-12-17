# Which local laws can predict mesh improvement?

## Predictions before looking at validation results

These are deductions from Maxwell's equations and the wire assembly in
`necneo/kernels/{wire,electric,profile}.py`. The controls are the free-space,
unloaded, voltage-driven models in `fixtures.py`. Use peak phasors with
\(e^{i\omega t}\), physical lengths in metres and the outgoing Green function
\(e^{-ikR}/(4\pi R)\). Keep the drive span fixed when changing the mesh.

**A closed box in air checks the field evaluator.** With
\(\mathbf S=\mathbf E\times\mathbf H^*/2\), the two curl equations give

\[
 \nabla\cdot\mathbf S=-\mathbf E\cdot\mathbf J^*/2
       + i\omega(\epsilon |\mathbf E|^2-\mu|\mathbf H|^2)/2.
\]

Any prescribed filament current, including a wildly wrong one, radiates
fields satisfying this equation off its support. Charge follows from
\(i\omega\rho=-\nabla\cdot\mathbf J\), including endpoint terms. In lossless
air the real flux through a closed box vanishes. Around the whole source it
equals the far-field power \(P_\infty\) on every enclosing surface. Both tests
should pass even if we double the current at fixed drive. A failure can
expose quadrature error, inconsistent field kernels or a surface crossing
sources. A box cutting a filament needs source work and a prescription for
its singular self field. Imaginary flux generally need not vanish.

**The metal boundary supplies a genuine local test.** On a smooth closed
surface enclosing the filaments take \(\mathbf n\) pointing into air and
\(\mathbf K=\mathbf n\times\mathbf H^+\). Then
\(\mathbf n\cdot\mathbf S=-\mathbf E_t\cdot\mathbf K^*/2\).
For an exterior PEC problem with a prescribed tangential drive
\(\mathbf g\), the target is \(\mathbf r=\mathbf E_t+\mathbf g=0\).
Integrating over sides, ends and feed gives

\[
 P_\infty-\tfrac12\Re\int \mathbf g\cdot\mathbf K^*\,dA
    =-\tfrac12\Re\int\mathbf r\cdot\mathbf K^*\,dA .
\]

Thus a large field defect can do little real work, and signed defects can
cancel. Zero local real work alone does not establish the PEC condition.
For a reconstructed filament field, \(\mathbf K\) is an exterior trace.
Even on a straight cylinder \(\oint H_\phi a\,d\phi\) includes displacement
current through the disk by Ampère's law. Replacing it by the line current,
omitting end surfaces or assuming zero azimuthal field near another wire
changes the test. A real feed gap needs its own boundary data.

**What the discrete solve buys.** On segment \(j\) of length \(h_j\) the
recovered current is \(I_j(s)=A_j+B_j\sin(ks)+C_j\cos(ks)\), with origin at
the midpoint. It is the recovered current in amperes that enters the work,
not an expansion coefficient. Write \(g_j=V_j/h_j\). The solved equation is
the assembled axial field at the midpoint plus \(g_j\) equal to zero.
For the ordinary kernel the transverse separation in each source interaction
is softened to \(\sqrt{\rho_\perp^2+a_j^2}\). For a straight collinear wire
this gives the axial surface field. In general it is neither a single point
on a physical tube nor its exact azimuthal average. The second tangential
component has no equation.

To test a finite drive, extend \(g_j\) uniformly over its segment. This
extension agrees with the row but the row alone cannot specify an actual
gap field. A continuous axial field at a drive edge must have two one-sided
residuals differing by \(V_j/h_j\) in magnitude of the jump. Hence

\[
 \max(|r_-|,|r_+|)\ \ge\ |V_j|/(2h_j).
\]

This applies at straight unchanged-radius transitions into passive wire.
Even perfect refinement of the passive side cannot remove this peak.
Shrinking the driven segment at fixed voltage increases the bound and
changes the excitation.

### An accounting identity in watts

Let \(E_T(s)\) be the exact continuous ordinary softened field of the
*computed* current, with no distant-element shortcut. Define
\(P_T=-\Re\sum_j\int I_j^* E_T\,ds/2\),
\(P_m=\Re\sum_j V_j I_j(0)^*/2\), and
\(\bar I_j=A_j+C_j\operatorname{sinc}(kh_j/2)\), where
\(\operatorname{sinc}(x)=\sin(x)/x\). Adding and subtracting the midpoint
field gives an exact split

\[
\begin{aligned}
 P_\infty-P_m={}&(P_\infty-P_T) \\
 &-\tfrac12\Re\sum_j\int I_j^*(s)[E_T(s)-E_T(0_j)]\,ds \\
 &-\tfrac12\Re\sum_j h_j\bar I_j^*[E_T(0_j)+g_j] \\
 &+\tfrac12\Re\sum_j V_j[\bar I_j-I_j(0)]^* .
\end{aligned}
\]

The four contributions are the choice of field operator, variation between
test points, differences at test points, and averaging the feed current.
The third vanishes for exact solves with this same operator. Legacy integration,
rounded constants, KH point elements and the extended kernel can move it.
The fourth is computable without fields and need not be small if \(C_j\)
is large. Only replacing the integrals by the midpoint rule **and** using
the assembled operator would make the discrete balance automatic. This
identity uses line work. It does not equate \(P_T\) with closed-tube flux.

**Quantitative prediction for the straight, uniform-radius half-wave control.**
For any current on that line, use the same \(k,\eta\) throughout. Then

\[
 P_T=\int J_0(ka\sin\theta)\,dP_\infty(\theta,\phi),\qquad
 0\le P_\infty-P_T\le (ka)^2 P_\infty/4 .
\]

To see why, the axial operator is \(-i\eta(k^2+\partial_z^2)G/k\).
Its kernel is even in axial separation, so the imaginary part of the kernel
drops out of the real quadratic form even for complex currents. Its real
part uses \(-\sin(kR)/(4\pi R)\) in place of the imaginary part of \(G\).
Write \(\operatorname{sinc}(kR)\) as the spherical mean of
\(e^{ik\mathbf u\cdot\mathbf R}\). The axial derivative gives
\(k^2\sin^2\theta\). The two current integrals give the modulus squared of
\(F=\int I(z)e^{ikz\cos\theta}dz\). The transverse displacement contributes
the azimuthal mean of \(\cos(ka\sin\theta\cos\phi)\), namely \(J_0\).
The remaining density is
\(dP_\infty=\eta k^2\sin^2\theta |F|^2d\Omega/(32\pi^2)\).
The bound follows from \(0\le 1-\cos x\le x^2/2\).
This small **real-power** bound says nothing comparable about reactance,
pointwise fields or a non-collinear structure.

### Consequences for refinement

1. Predict exact exterior power conservation even for a deliberately
   perturbed current. On the half-wave control, direct line work and the
   angular integral above should agree to quadrature accuracy. Any excess
   midpoint power discrepancy beyond the bound must involve the other terms.
2. Predict persistent feed-edge peaks even when other observables stabilize.
   An unresolved axial residual away from such edges is a plausible place
   to try a split. A large azimuthal residual near a bend or a neighbouring
   conductor may survive every axial split because the trial currents
   cannot flow around the circumference.
3. Predict no universal ranking by local real flux or residual magnitude.
   For a fixed invertible reference system \(Mx=b\), a transferred coarse
   solution \(y\) and a linear observable \(q^*x\), the error is exactly
   \(q^*(x-y)=z^*(b-My)\) with \(M^*z=q\). Phase, conditioning and coupling
   to the observable matter. NEC bisection also changes neighbour supports
   and the test set. Check equal-cost splits against a fixed reference,
   including the possibility that *every* split makes the observable worse.
   Sensitivity to perturbations of a fixed matrix, change under remeshing,
   and error against the physical antenna are three different questions.
