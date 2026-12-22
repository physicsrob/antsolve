# Which polarization fields matter in a round jacket?

For **metal radius 1 mm and jacket radius 1.5 mm**, use both azimuthal
and axial polarization. One axial profile recovers over 99.5% of the loading at
$|p|a=1$ for the first three angular harmonics. At $|p|a=10$ it misses
about 30%. At a flush tip, resolving the radial dependence can matter
much more than allowing charge on the end face.

These are **electrostatic tests with prescribed free charge**. The air
inside the cylindrical sheet participates. A driven antenna also has a
vector potential, radiation, neighbours, bends and unknown current.
The percentages here do not bound its port impedance or heating.

## A charge on an infinite cylinder

Use units of metal radius $a$, outer radius $d=b/a$, and harmonics
$e^{im\phi+ips}$. Write $x=|p|a$. At $a=1$ mm and 7.1 MHz,
$k_0a=0.0001488$. The feed and edges can excite much shorter axial scales.
Let $G$ be the potential at the metal per unit line charge in
[the annulus normalization](../../physics/jacket/README.md). In vacuum
the potential matrix on the two circles is
$S_{ij}=I_m(x r_{\min})K_m(x r_{\max})$. The exact $G$ follows by
matching potential and normal displacement at both circles, with a unit
displacement jump at the metal. [The modal calculation](modes.py)
uses scaled Bessel functions throughout.

The table gives the **percentage of dielectric loading missed**,
$100\,\Re(G_{\rm trial}-G)/\Re(S_{11}-G)$, for $d=1.5$ and
$\epsilon=2.3-j0.01$. Each column permits a different polarization field.

| $m$ | $x$ | Radial | Transverse | With one axial profile | Order 4 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | $k_0a$ | 0.00058 | 0.00058 | <0.00001 | <0.00001 |
| 1 | $k_0a$ | 63.37 | <0.00001 | <0.00001 | <0.00001 |
| 0 | 0.2 | 24.46 | 24.46 | 0.0259 | <0.00001 |
| 1 | 0.2 | 59.95 | 2.77 | 0.0150 | <0.00001 |
| 2 | 0.2 | 59.48 | 0.59 | 0.0157 | <0.00001 |
| 0 | 1 | 43.52 | 43.52 | 0.476 | <0.00001 |
| 1 | 1 | 50.35 | 26.24 | 0.479 | 0.000018 |
| 2 | 1 | 55.01 | 10.58 | 0.458 | 0.000048 |
| 0 | 10 | 69.08 | 69.08 | 30.05 | 0.212 |
| 0 | 100 | 96.05 | 96.05 | 87.56 | 47.04 |

### A two-surface approximation

Write $\chi=\epsilon-1$ and absorb $2\pi$ into polarization $P$.
For real $\chi>0$, minimize the sum of the vacuum energy of free plus
bound charge and the material cost $\int |P|^2 r\,dr\,d\phi\,ds/(2\pi\chi)$.
Use divergence-free fields in the homogeneous shell.
With $F=rP_r$ the bound charges are $(-F(1),F(d))$ per unit angle
and axial length in this normalization. The radial trial sets $F=u$
with no other component. It cannot change the outer charge independently.

For transverse polarization let $\ell=\log r$ and $L=\log d$.
For $m=0$ keep the radial trial. For $m>0$ choose

$$
F=\frac{u\sinh(m(L-\ell))+v\sinh(m\ell)}{\sinh(mL)},
\qquad rP_\phi=-\frac{\partial_\ell F}{im}.
$$

This minimizes $\int_0^L (|F|^2+|\partial_\ell F/m|^2)\,d\ell$ at
fixed traces, so it is exact at $x=0$. Add an axial field by adding
$-t\partial_s w$ to $F$ and setting $rP_s=w\partial_r t$ with
$t=(r^2-1)/(d^2-1)$. The growth of $rP_s$ with radius makes $P_s$
constant. The new outer charge is reduced by $\partial_s w$.

At order $N$ replace $t$ by each of the first $N$ integrated orthonormal
shifted Legendre polynomials, starting with $t$ itself. For $m>0$ also
add the $N-1$ higher primitives in $\ell/L$ to the transverse field.
On an infinite straight run, modes above order one have zero radial
traces. They add only local material terms. At $x=100$, order 16 misses
less than 0.016% in all three harmonics. Any fixed radial resolution eventually fails to resolve the
$1/x$ layer next to the metal. For instance, the radial trial gives
$G_{\rm trial}/S_{11}\to1$ while $G/S_{11}\to2/(1+\epsilon)$.

For charge map $Q$ and material Gram matrix $M$, solve
$(M+\chi Q^T S Q)y=-Q^T S e_1$ in a real harmonic basis. The polarization
coefficients are $\chi y$. The stationary response
$G_{\rm trial}=S_{11}+\chi e_1^T S Q y$ continues to complex materials.
The positive heat check is $\Im G_{\rm trial}=-\Im(\epsilon)y^* M y$.
The energy bounds below require real materials.

On a bend with parallel transported frame and longitudinal scale factor
$h$ from [the tube basis](../../../antsolve/solvers/joint/round.py), divide
the straight $P_r$ and $P_\phi$ by $h$ and keep $P_s$. This preserves
the flux through each coordinate face and thus the divergence constraint.
The material integral acquires weights $1/h$ for the two transverse
components and $h$ for the axial one. The straight-cylinder errors
above cannot quantify curvature effects.

## Is it safe to set the axial polarization to zero at a tip?

End a semi-infinite jacket at $s=0$. Spread unit opposite charges on two
adjacent intervals of width $h$. In the flush case the pair spans
$[-2h,0]$ under the jacket. In the cut case the pair spans $[-h,h]$. Take $\epsilon=2.3$. Entries are outward-rounded bounds on the
**percentage increase in total charge energy** relative to the actual
jacket. Both trials suppress end-face charge. The first allows arbitrary
radial profiles. The second uses only $F=u-tw'$.

| Geometry | $d$ | $h/a$ | Zero end charge alone | One axial profile and zero end charge |
| --- | ---: | ---: | ---: | ---: |
| Flush | 1.5 | 0.05 | 0.435–0.461 | 41.54–41.58 |
| Flush | 1.5 | 0.5 | 0.225–0.241 | 5.97–6.00 |
| Flush | 1.5 | 1 | 0.233–0.248 | 2.03–2.06 |
| Flush | 1.5 | 4 | 0.101–0.156 | 0.24–0.30 |
| Cut | 1.5 | 0.5 | 5.64–5.71 | 7.86–7.90 |
| Flush | $1.85/0.315$ | 0.5 | 0.399–0.425 | 42.54–42.58 |

### Two independent bounds for each restriction

[The edge calculation](edge.py) reuses the [meridian mesh and
quadrature](../../lab/transition/method.md). In its units minimize
$\|D-P\|^2+\|P\|^2/\chi$ with $\nabla\cdot D=q$ prescribed and $P$
zero outside the jacket. For unrestricted $P$ pointwise elimination
recovers $\int |D|^2/\epsilon$. For fixed $P$, eliminating $D$ gives
the vacuum energy above. The **upper bound** uses streams, for example
$r(P_r,P_s)=(\partial_s f,-\partial_r f)$. A constant stream on the cut
gives zero end charge. Use tensor cubics for both streams or restrict
$f$ to $U(s)-t w(s)$ with continuous quadratics in $s$. Then $u=U'$.

For a **lower bound** test with a potential $V$. Complete the square
against $-\nabla V$ to obtain
$2\langle q,V\rangle-\|\nabla V\|^2-2\langle P,\nabla V\rangle+\|P\|^2/\chi$.
Inside the shell replace the last gradient by $\nabla(V-\psi)$ where
$\psi$ vanishes on the sidewalls. It can vary on the cut if $P_s=0$
there. Integration by parts gives $\langle P,\nabla\psi\rangle=0$.
Minimizing over arbitrary $P$ now gives $-\chi\|\nabla(V-\psi)\|^2$
for the last two terms.

For the one-profile restriction use instead

$$
\langle P,\nabla V\rangle=\int [u(V_d-V_1)+w'(\alpha-V_d)+w\alpha']\,ds.
$$

Here $V_j=V(j,s)$. Integration by parts permits arbitrary $\alpha$ at
the cut when $w=0$. Otherwise set
$\alpha(0)=\int_1^d V(r,0)\partial_r t\,dr$.
Relax $u,w',w$ independently in the remaining quadratic. Maximize the
result using cubic potentials and multiplier. All trial fields extend by
zero at the artificial boundary $64a$ away. The bounds cover truncation
and discretization in exact arithmetic. Roundoff is outside the proof.

Run with NumPy and SciPy from the checkout. The second command recomputes
the table inputs, including the controls with end charge allowed.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m unittest experiments.sleeve.principle.test_principle
python -m experiments.sleeve.principle.study
~~~
