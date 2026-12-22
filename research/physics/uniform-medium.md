# An antenna immersed in one material

[Immersed dipole results](../../experiments/physics/immersion/README.md)

**First experiment.** A bare, perfectly conducting dipole at 150 MHz in an infinite lossless dielectric with $\epsilon_r=4$ should have half its vacuum impedance at 300 MHz. At the same imposed voltage over the same span, the two solutions should agree on the electric field at every fixed point and on the gain pattern. The magnetic field and accepted power should double in the dielectric.

Immersion was a [NEC-3 capability](https://kirkmcd.princeton.edu/examples/NEC_Manuals/NEC4TheoryMan.pdf#page=11). Here the material fills all space outside the metal. A tank wall, jacket or soil surface introduces a separate boundary problem. Start with linear isotropic, nonmagnetic material, real positive $\epsilon=\epsilon_0\epsilon_r$, and conductivity $\sigma\ge0$. Leave deck compatibility unchanged.

## The lossless control

For $n=\sqrt{\epsilon_r}$ and $\sigma=0$, the wave number at $f$ matches vacuum at $nf$, while wave impedance scales by $1/n$. Substitution into Maxwell's curl equations preserves the imposed electric field and multiplies magnetic field and conductor current by $n$. Thus for an unloaded perfect conductor with unchanged feed geometry,

$$
Z(f,\epsilon_r,0)=Z_0(nf)/n,\qquad
\partial_{\epsilon_r} Z =
\frac{nf Z_0'(nf)-Z_0(nf)}{2n^3}.
$$

Here $Z_0$ is the vacuum **input** impedance. See [Mirmoosa et al., p. 4, footnote 2](https://arxiv.org/pdf/1901.02777#page=4). Check both components of the derivative using a vacuum frequency sweep on fixed cuts. For a regular solution analytic in complex permittivity, the one-sided conductivity slope at zero must also approach $-j\,\partial_{\epsilon_r} Z/(\omega\epsilon_0)$ under refinement. This checks attenuation signs without requiring a second lossy solver.

**Moderate difficulty for lossless wires.** Use real phase wavelength in [geometry](../../antsolve/kernels/wire.py#L250) and [initial mesh selection](../../antsolve/design/solver.py#L313). Scale wire reactions and [electric field projection per ampere](../../antsolve/solvers/fields.py#L55) by the material impedance ratio. Update [gain normalization](../../antsolve/design/solver.py#L293). Keep the impressed voltage and its [mean-current projection](../../antsolve/solvers/kernels.py#L540). Evaluating the entire problem at $nf$ is an efficient shortcut for unloaded perfect conductors. Once components enter, evaluate them at physical frequency, since [loads currently infer frequency from vacuum wavelength](../../antsolve/kernels/loads.py#L71). Keep one consistent vacuum reference throughout the comparison.

## What loss changes

With $e^{j\omega t}$ use $\epsilon_c=\epsilon-j\sigma/\omega$, $k=\omega\sqrt{\mu_0\epsilon_c}=\beta-j\alpha$ with $\alpha\ge0$, $\eta=\omega\mu_0/k$, and $G=e^{-jkR}/(4\pi R)$. Keep geometry and [basis functions](../../antsolve/solvers/sinusoidal.py#L97) real, using $\beta$ for the basis and complex $k$ for propagation. Resolve both phase and attenuation on the mesh. Prototype direct Galerkin integration with Coulomb subtraction, retaining the vector and charge terms with coefficients $j\omega\mu_0$ and $1/(j\omega\epsilon_c)$ and both endpoint traces. Use this to qualify any analytical acceleration.

**High difficulty for loss.** [Small-pair stabilization](../../antsolve/solvers/integrals/pairs.py#L129) overwrites the imaginary part of a reaction using a real-wave-number identity. Reusing it risks erasing real dissipation. Also [line-charge sampling](../../antsolve/solvers/kernels.py#L142) assumes current divergence alone determines stored charge. On a bare perfect conductor, outward conduction contributes $(\sigma/\epsilon)q$ per metre, so $I'+(j\omega+\sigma/\epsilon)q=0$ away from the feed. Distinguish this physical charge from equivalent source charge. [Leakage depends on insulation](https://summa.unm.edu/notes/In/0147.pdf#page=23). Fix the physical feed span and vary its width separately to expose [gap-current sensitivity](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote61.pdf#page=22).

## Decisive checks

For $\sigma>0$ the far electric field scales as $e^{-j\beta r-\alpha r}/r$. Its leading outward power density is $\tfrac12\operatorname{Re}(1/\eta)|\mathbf{E}_t|^2$. Power reaching infinity vanishes. Optimize the fraction of accepted power crossing a specified enclosing surface, recording its location. A differentiable objective needs a tensor field path because [exterior projection detaches inputs](../../antsolve/kernels/exterior.py#L102). Extend the [flux tests](../../tests/test_solver_flux.py#L21) to two nested surfaces enclosing all wires. Integrate the full Poynting vector there and require

$$
P_{\mathrm{inner}}-P_{\mathrm{outer}}=\tfrac12\int_{\mathrm{shell}}\sigma|\mathbf E|^2\,dV .
$$

Compare fields and outward flux against [the Hertzian dipole, Eqs. 6–7](https://arxiv.org/pdf/1901.02777#page=2). Reject persistent imbalance beyond independently refined quadrature error. This shell test alone cannot validate feed impedance. Compare its trend with [King and Harrison, Table 1](https://nvlpubs.nist.gov/nistpubs/jres/64D/jresv64Dn4p365_A1b.pdf#page=13), an approximate calculation at 6 MHz with half-length $h$, $h/a=75$ and $\beta h=\pi/2$ **in each medium**.
