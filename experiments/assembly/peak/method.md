# Reconstructing the hybrid cube

[Results](README.md) · [Decisions after the first point](protocol.md) · [Calculation](study.py)

## A wire and two representations of the same cube

Use the dimensions and polynomial orders from
[Ilić et al., pp. 1456–1457](https://www.engr.colostate.edu/~notaros/Papers/2009_Higher%20order%20hybrid%20FEM-MoM.pdf#page=5).
A 1 m PEC wire of diameter 1 mm lies along $z$ between ±0.5 m.
The cube occupies $0.01\le x\le1.01$ m and $|y|,|z|\le0.5$ m.
Its relative permittivity is 2, with no loss. The baseline places the
wire axis 10 mm from the face.

Use the existing [wire matrix and drive](../../physics/ilic/README.md)
and [external surface equations](../../physics/peak/method.md). Keep
the original phasor convention $e^{j\omega t}$, wave number
$k=6.283185308 f_{\rm MHz}/299.8$ rad/m and impedance $\eta=376.73$ Ω.
All comparisons use the exact same geometry and metal equations unless
explicitly varied. The previous experiment uses two boundary integral
operators, one for air and one for the interior. Here a finite-element
reaction replaces the second operator.

The [reference cited for the pure MoM curve](https://www.engr.colostate.edu/~notaros/Papers/T-AP_Aug_2004.pdf#page=2)
describes the two-domain integral equations and polynomial current
spaces. Its examples cover a reflector, spheres and a cylinder with
wire monopoles. The discretization of that curve in Fig. 6 remains
unknown. Our direct comparison uses the hybrid symbols.

## Interior curl equation

Under reflection, only the quarter $y,z\ge0$ is needed. The symmetry
plane $y=0$ is a magnetic wall, giving a natural boundary condition.
The other plane, $z=0$, is an electric wall. The tangential electric
field vanishes there.

On each axis form a continuous scalar space of degree $p$. Share the
endpoint values across successive cells, with internal modes
$P_\ell-P_{\ell-2}$ for $2\le\ell\le p$ using Legendre polynomials.
Remove the first endpoint on $z$. In that space, solve

$$
\int f_i' v'\,dx = a_i^2\int f_i v\,dx,\qquad
\int f_i f_j\,dx=\delta_{ij}.
$$

The nonzero derivatives $f_i'/a_i$ are an orthonormal basis for
discontinuous polynomials through degree $p-1$. For the $x$ component of
$E$, use $f_i'(x) f_j(y) f_l(z)/a_i$. Permute the differentiated axis
for the other two components. This gives tangential continuity even
when the normal field jumps. Each component therefore spans degree four
along its own axis and degree five in the other two for $p=5$.

The model B mesh has two cells per full dimension. The full field space
has $3\cdot10\cdot11^2=3630$ coefficients. The quarter problem has
$10\cdot6\cdot5+11\cdot5\cdot5+11\cdot6\cdot5=905$. On the 24 squares
the two order-four surface currents together have 1,536 coefficients,
384 after symmetry. The two sixth-degree wire arms contribute 11
coefficients, six after symmetry.

The weak curl-curl equation of
[Ilić et al., Eqs. 15–24](https://www.engr.colostate.edu/~notaros/Papers/2009_Higher%20order%20hybrid%20FEM-MoM.pdf#page=4)
now splits into independent systems for each
$a=(a_i,a_j,a_l)$. Orthogonality of scalar modes and normalized
derivatives gives

$$
F_a=(a^Ta-k^2\epsilon_r) I-aa^T,\qquad
F_a^{-1}=\frac{I-aa^T/(k^2\epsilon_r)}{a^Ta-k^2\epsilon_r}.
$$

Only components with a nonzero derivative exist. This diagonalization
uses a homogeneous material and a Cartesian mesh. The
[implementation](interior.py) skips no terms in the tensor-product
space. It rejects frequencies too close to a zero denominator. A
general treatment of interior resonances would need other machinery.

## Matching both field traces

Use outward normal $n$, electric surface current $J=n\times H$ and scaled
magnetic surface current $m=-n\times E/\eta$. Let $e_l$ denote the
interior field basis and $j_i,m_i$ the surface basis functions for the
two symmetries. Form the real overlaps

$$
C_{li}=\int_S e_l\cdot j_i\,dS,\qquad
T_{ij}=\int_S j_i\cdot(m_j\times n)\,dS.
$$

Use the exterior principal-value matrix $D_0$ from the earlier
[Gaussian kernel integration](../../physics/peak/method.md#integrating-without-singular-samples).
Equations 7 and 8 of the
[paper](https://www.engr.colostate.edu/~notaros/Papers/2009_Higher%20order%20hybrid%20FEM-MoM.pdf#page=3)
use exterior limits. The exterior magnetic field of $J$ includes
$J\times n/2$, and the electric field of $m$ includes
$-\eta m\times n/2$. Combining these jumps with the explicit
$J\times n$ term in the magnetic equation gives

$$
D=D_0+
\begin{pmatrix}
jk\eta C^TF^{-1}C & \eta T/2 \\
-\eta T^T/2 & 0
\end{pmatrix}.
$$

Solve the [same coupled wire equations](../../physics/peak/method.md#projecting-the-interaction)
with this $D$. Use an ordinary transpose to exchange source and test.
Use conjugation in power. In a lossless body $F$ is real symmetric, so
the added matrix is skew-Hermitian. Its quadratic form contributes zero
real work **for any discrete current**. A precise power balance is
therefore consistent with a poor approximation of the boundary field.

The [tests](test_peak.py) use the analytic plane wave
$E=\hat z\exp(-jk\sqrt{\epsilon_r}x)$ at $k=0.4$ rad/m and
$\epsilon_r=2$. A separate face quadrature fits the equivalent currents
and tests the tangential electric and magnetic fields directly. The
computed electric trace and both signed jumps reproduce the corresponding
tested fields within $10^{-6}$ relative.

## Separating the generator and bare-wire kernel

The paper specifies a lumped generator and two wire segments. The
count of 1,547 exterior coefficients leaves eleven for the wire.
The six independent even current functions below are one inference.
For $u=|z|/(0.5\ {\rm m})$, the functions are $(1-u)P_i(2u-1)$,
$i=0,\ldots,5$. For a point source at $u=0$, use their values there
both to drive and to measure. This follows the point excitation of
[Notaroš and Popović, Eq. 11](https://www.engr.colostate.edu/~notaros/Papers/EABE_Apr_2003.pdf#page=4).
The distributed control averages the same functions over 10 mm of
continuous metal. Neither model specifies a physical gap.

The baseline integrates uniformly around each ring. In a separate
[reduced-kernel control](https://www.engr.colostate.edu/~notaros/Papers/EABE_Apr_2003.pdf#page=2)
the wire self term samples the field of an axial filament one radius
away. The [test](test_peak.py) compares that spectral integral with the
direct real-space interaction of two triangular currents. The loaded
control first changes only the bare self term, then places the coupling
to the cube on the axis too. All these variations keep the cube fixed.
An additional case moves the cube out by 0.5 mm to give 10 mm of actual
metal clearance.

## Changing the two grids separately

One transverse cut changes both field coefficients in the volume and
current coefficients on the exterior. For a diagnostic, insert it into
just one space and keep the other space fixed. The jump matrix still uses
the surface grid alone. Only the overlap $C$ mixes the two grids.

In one axis let $L_i$ denote the Legendre polynomials on individual
field cells and $Q_j$ their counterparts on current cells. Form
$G_{ij}=\int L_i Q_j\,dy$ on every intersection using Gauss quadrature
exact through the sum of the two degrees. The scalar modes above store
their moments against $L_i$. Multiplying those rows by
$\mathrm{diag}(\int L_i^2\,dy)^{-1}G$ produces their moments against
$Q_j$. Apply the same map to the derivative modes. A [test](test_peak.py)
transfers all polynomials of degree four from one cell into two
unequal cells, checks the known linear coefficients and recovers the
original mass matrix.

Both grids cover the same physical domain. This diagnostic changes
the approximation spaces. A mismatched pair of spaces may have its
own stability problems. Compare both against the two matching-grid
solutions and the transparent control.
