# Matching a pair of coated circular conductors

Let conductor $i$ have metal radius $a_i$, outer radius $b_i$, relative
permittivity $e_i$ and centre spacing $D>b_1+b_2$. For a bare core set
$b_i=a_i$ and $e_i=1$. Take charges $+Q,-Q$ per metre and measure
potential in units of $Q/(2\pi\epsilon_0)$. If the resulting difference
is $P$, the complex capacitance per metre is $C=2\pi\epsilon_0/P$.
In each local polar frame, angle zero points toward the other wire.
Divide the local potential by the sign of the local charge. Reflection
in the line of centres leaves only cosine harmonics.

The [earlier equal-wire calculation](../../physics/jacket/pair.py) used
one set of outgoing coefficients. Here the two sets are independent.
Fourier potentials on round insulated wires are also developed in
[Luo, Niasar and Vaessen, equations 3–5](https://doi.org/10.1109/TPWRD.2025.3554662).
The calculation below uses boundary matching and subtracts an analytic
vacuum field before solving for the polarization.

## Translation and matching

Set $x_i=b_i/D$ and $\ell_i=\log(b_i/a_i)$. Use the outward potential

$$
-\log(r_i/D)+\sum_{n\ge1}\frac{d_{in}}{\sqrt n}
     (b_i/r_i)^n\cos(n\phi_i).
$$

The other conductor contributes a constant and regular harmonics
$-g_{in}(r_i/b_i)^n\cos(n\phi_i)/\sqrt n$. Expanding
$\log(1-z)$ and $(1-z)^{-m}$ about the receiving axis gives

$$
g=f+A d,\qquad f_{in}=x_i^n/\sqrt{n},\qquad
A_{1n,2m}=\sqrt{nm}\,\frac{(n+m-1)!}{n!m!}x_1^n x_2^m .
$$

Each diagonal block of $A$ is zero. The second cross block is the
transpose of the first. Evaluate the combined coefficient in logarithms
to retain finite values even for large individual binomial coefficients.

A jacket harmonic vanishes on the equipotential core. Its radial shape
with unit value at $b_i$ is
$\sinh(n\log(r/a_i))/\sinh(n\ell_i)$. Write $t_{in}=\tanh(n\ell_i)$.
At the outer surface the harmonic has amplitude $(d_{in}-g_{in})/\sqrt n$.
Matching normal displacement gives $-d-g=e_i(d-g)/t$ coefficient by
coefficient. Thus

$$
d=R g,\qquad R_{in}=\frac{e_i-t_{in}}{e_i+t_{in}},\qquad
P=\sum_i\left[\log(D/b_i)+\ell_i/e_i\right]-f^\mathsf{T}d .
$$

Here $R$ acts diagonally. The voltage follows from the mean over each
circle. All nonconstant regular harmonics vanish at its centre. With
$t=0$ the reflection factor is exactly one.

## Subtract the exact air field

The [line-charge images for unequal cylinders](https://eng.libretexts.org/Bookshelves/Electrical_Engineering/Electro-Optics/Electromagnetic_Field_Theory%3A_A_Problem_Solving_Approach_%28Zahn%29/02%3A_The_Electric_Field/2.06%3A_The_Method_of_Images_with_Line_Charges_and_Cylinders)
lie distances $s_i$ toward the other axis. In vacuum

$$
s_i=\frac{a_i^2}{D-s_j},\qquad
P_0=\operatorname{acosh}\frac{D^2-a_1^2-a_2^2}{2a_1a_2},\qquad
g^0_{in}=\frac{1}{\sqrt n}\left(\frac{b_i}{D-s_j}\right)^n .
$$

Choose the root inside each metal core. Evaluate the potential using
$2\operatorname{asinh}\sqrt{(D-a_1-a_2)(D+a_1+a_2)/(4a_1a_2)}$
to preserve small gaps. Denote the vacuum reflection by $R_0$. The
difference $R-R_0=2t(e-1)/[(1+t)(e+t)]$ remains accurate near air.
Truncate each contrast expansion at $N$ harmonics and solve

$$
(I-RA)\delta d=(R-R_0)g^0,\qquad g=g^0+A\delta d.
$$

Since $f=(I-AR_0)g^0$ and $(I-R_0 A)\delta d=(R-R_0)g$, reciprocity
reduces the voltage change to

$$
P=P_0-\sum_i\ell_i\frac{e_i-1}{e_i}
       -(g^0)^\mathsf{T}(R-R_0)g .
$$

The transpose is bilinear. Transparent layers give exactly the bare
voltage while retaining material derivatives. An explicit transparent
layer still requires convergence of the fields for those derivatives.

## Heat and sensitivities

For each annulus integrate the squared field of the normalized potential
$\phi$ and divide by $2\pi$. The radial mean gradient is $-1/(e_i r)$.
Cosines of different degrees are orthogonal. By Green's identity the
gradient norm squared of the radial shape times $\cos(n\phi_i)$ integrates
to $\pi n/t_{in}$. Substituting the boundary amplitude gives

$$
U_i=\frac{\ell_i}{|e_i|^2}+
    \sum_n 2t_{in}\left|\frac{g_{in}}{e_i+t_{in}}\right|^2,\qquad
G_i=\omega\,2\pi\epsilon_0\frac{-\Im(e_i)U_i}{|P|^2}.
$$

A peak differential voltage $V$ dissipates $|V|^2G_i/2$ watts per metre
in jacket $i$. Test $\Im P=\sum_i-\Im(e_i)U_i$ directly even at weak
loss. The complex material derivative uses the unconjugated field product.
Differentiating the reciprocal equation gives
$dR/de=2t/(e+t)^2$ and

$$
\frac{\partial C}{\partial e_i}=
\frac{2\pi\epsilon_0}{P^2}
\left[\frac{\ell_i}{e_i^2}+\sum_n 2t_{in}
  \left(\frac{g_{in}}{e_i+t_{in}}\right)^2\right].
$$

At $e_1=e_2=1$, set $\rho_i=b_i/(D-s_j)$. The bracket then sums exactly
to $\ell_i+\tfrac12\log[(1-(a_i/b_i)^4\rho_i^2)/(1-\rho_i^2)]$.
The transparent-layer test checks this limit and its loss slope.

## Propagation

Take $c=2\pi/(6.283185308/299800000)$ m/s, $\eta=376.73$ Ω and
$\epsilon_0=1/(\eta c)$, consistent with the
[other modern electromagnetic operators](../../../antsolve/solvers/joint/types.py).
With permeability unchanged, the magnetostatic inductance is
$L=1/(c^2 C_\mathrm{air})=\eta P_0/(2\pi c)$.
Use the [transmission-line equations 17–23](https://eng.libretexts.org/Bookshelves/Electrical_Engineering/Electronics/Microwave_and_RF_Design_II_-_Transmission_Lines_%28Steer%29/02%3A_Transmission_Lines/2.02%3A_Transmission_Line_Theory)
with series impedance $j\omega L$ and total shunt admittance $j\omega C$.
This already includes $G=\sum_i G_i=-\omega\Im C$.

$$
Z_0=\sqrt{L/C},\quad \gamma=j\omega\sqrt{LC},\quad
\epsilon_\mathrm{eff}=P_0/P,\quad v_p=\omega/\Im\gamma .
$$

Use principal square roots and $e^{j\omega t-\gamma z}$.
The forward power $|V|^2\Re(1/Z_0)/2$ decays at rate $2\Re\gamma$.
The [tests](../../../tests/coated/test_section.py) compare that decay
with the sum of the two area losses.
