# Coulomb moments on two open coaxial sheets

The [reference](reference.py) tests a straight tube without a solver import.
Each sheet contributes the measure $ds\,d\phi/(2\pi)$ to the integral
of $1/(4\pi R)$. The inner radius $a$ and all panel lengths are fixed.
Differentiating with respect to $b$ moves one point in $G_{ab}$, both
points in $G_{bb}$ and neither in $G_{aa}$.

## Project the angles first

For axial separation $z$ and sheet radii $r,s$, put
$d=\sqrt{z^2+(r-s)^2}$, $e=\sqrt{z^2+(r+s)^2}$, $h=d+e$ and $q=4rs/h^2$.
Then $R=(h/2)|1-q e^{i\theta}|$ for angle difference $\theta$.
Expanding the two conjugate inverse square roots and matching powers gives

$$
\left\langle\frac{\cos(n\theta)}{R}\right\rangle_\theta
=\frac{2q^n}{h}\frac{(1/2)_n}{n!}
\,{}_2F_1(1/2,n+1/2;n+1;q^2).
$$

Averaging over the remaining angle multiplies this by $1/2$ for equal
nonconstant cosines or equal sines. Different modes have zero coupling.
Near coincidence use the logarithmic expansion of the hypergeometric
function in $x=4de/h^2=1-q^2$. Computing $x$ from distances keeps the
logarithm finite even when $q$ rounds to one. The code differentiates
both expansions analytically.

At fixed $z$ the intersection of the translated axial panels is an
interval. Each linear shape $1-2u$ averages to its midpoint value.
Their product averages to the product of those values plus the squared
overlap width divided by three times the two panel lengths. This gives
piecewise cubic weights for one remaining Gauss integral. Split where
the overlap changes slope, grade as $t^8$ at contact and use geometric
intervals away from contact.

## Independent checks

The [study](study.py) cuts every panel one quarter of the way along and
expresses the original basis on the two children. It compares both
complete matrices after this restriction. It also reverses integration
order for equal axial intervals of length $L$. For chord length $c$,
write $H=\operatorname{asinh}(L/c)$ and $v=L/(\sqrt{L^2+c^2}+c)$.
The exact axial integrals of $1/R$ are $2L(H-v)$ for two constants and
$2L(H-2v-v^3/3)/3$ for two linear shapes. Differentiating with respect
to $\log c$ gives $-2Lv$ and $-2Lv^3/3$ respectively. Adaptive angular
quadrature finishes this second calculation for each harmonic.

All checks use $a=1$ mm, $b/a=1.05$ and $1.5$, and harmonics through
nine. A Cartesian check places panels of lengths $0.4a$ and $0.9a$
on either side of a gap of $1.5a$. It evaluates every basis product
at 16 Gauss points along each panel and 48 equally spaced angles on
each ring. The distance and its derivative come directly from the
point coordinates and their radial velocities. This covers mixed
constant and linear terms, both sine and cosine rows and all four
combinations of sheets.

The other checks use successive panel lengths $(0.4,10^{-4},3,1600)a$.
For every entry divide the absolute difference by $\sqrt{G_{ii}G_{jj}}$ from the order
32 reference. Multiply derivatives by $b$ first. These are maxima over
both radius ratios. They measure integration accuracy on straight tubes.

| Change from reference | $G$ | $b\,\partial_b G$ |
| --- | ---: | ---: |
| Double order to 64 | 5.211e-14 | 4.753e-14 |
| Subdivide and restrict | 5.083e-14 | 4.673e-14 |
| Axial integrals first, equal intervals | 4.604e-14 | 6.070e-14 |
| Cartesian quadrature, separated panels | 2.004e-15 | 5.953e-16 |
| Surface solver, order 10 | 2.094e-9 | 9.582e-9 |
| Surface solver, order 14 | 3.306e-11 | 8.386e-12 |
| Surface solver, order 18 | 2.332e-11 | 7.837e-13 |

At order 10 the largest solver differences are in the ninth harmonic
of the outer sheet on the $3a$ panel for energy and the $1600a$ panel
for its derivative. The solver rows use the kernel in `e8b98b9`.

The first command needs NumPy and SciPy. The second also needs the
Antsolve dependencies and a C++17 compiler.

~~~sh
python -m experiments.sleeve.analytic.study
python -m experiments.sleeve.analytic.study --compare 10 14 18
~~~
