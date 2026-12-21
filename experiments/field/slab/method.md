# Volume check of a detached wall

The [protocol](protocol.md) specifies the antenna, 1 V drive, wall
position, material, field polarizations and comparison limits. The
model retains the wall's finite edges. It has no ground plane or support.

## Put all six material faces on cell boundaries

Use $n$ cells through the 150 mm thickness. The wall is an
$8n\times n\times16n$ array of equal cubes with side $h=0.15/n$ m.
The unknown is the three-component mean electric field in each cube.
Both the trial polarization and the testing weight are constant on the
cell. The [grid](grid.py) evaluates the free-space electric dyadic
with the [earlier weak cell integrals](../../physics/volume/vie.py).

For a source and a receiver cell with center offset $d$ in cell units,
the normalized interaction acts on $\chi E$ with
$\chi=\epsilon_r-1$. Integrate

$$
\left[(kh)^2 I + \nabla\nabla^T\right]
\frac{e^{-jkh|d+u|}}{4\pi|d+u|}
$$

against the product of the three overlap weights $1-|u_i|$ for
$u_i\in[-1,1]$. Transfer the derivatives to those weights, including
the delta functions in their second derivatives. This retains
depolarization even for a cell acting on itself. Use the singular
transformation for touching cells and lower quadrature orders for
more distant pairs. Reflections and coordinate permutations give all
offsets from the sorted nonnegative ones. Six zero-padded convolutions
suffice for the symmetric dyad. The two grid ends never wrap around
onto one another. Translation of the whole wall leaves this operator
$G$ invariant.

## Couple to the open wire

Use the [earlier doublet](../../assembly/wirecheck/system.py) with
smooth circular sections. Its real basis functions include both sine
and cosine modes, independent hoop current and a quadratic term for the
mean axial current. This reuses the conductor geometry and singular
integration of the [bend study](../../bends/methods.md). Bias common
to those wire self interactions can survive the comparison.

For wire current coefficients $i$, let $B i$ denote the cell-mean wire
field. [The coupling](coupling.py) integrates the free-space scalar
Green function $g=e^{-jkR}/(4\pi R)$ and its observation gradient
directly over the wire surface. With tangential current $J$,

$$
E_{\rm wire}=-j\eta\int_S
\left[k g J + (\nabla g)\frac{\nabla_S\cdot J}{k}\right]dS.
$$

The current is continuous across panel joins in its normal flux
and vanishes in that direction at the open ends. These conditions
remove edge terms from integration by parts. The [small field test](test_coupling.py)
also integrates the full electric dyad on arbitrary currents.

Sample the wire fields once in eight tiles, two across the width and
four up the height. Each extends 2 mm past the wall in both directions
of motion. Use tensor Chebyshev interpolation inside each tile and
integrate the resulting polynomials over cells. Differentiating the
averaging maps moves those cells along $+y$ without moving any samples.
The ordinary transpose $B^T$ returns the reaction from electric current
moments to the wire.

## Solve and differentiate

Write $Z_m$ for the wire matrix and $v$ for its real drive vector. Let
$m$ denote the material's electric current moments in A m and
$\alpha=jkh^3/\eta$. The coupled equations are

$$
Z_m i = v+B^T m,\qquad E=B i+G\chi E,\qquad m=\alpha\chi E.
$$

The [iterative solve](system.py) eliminates $i$ using a cached
factorization of $Z_m$. Every matrix product includes the full
metal response. For $i_0=Z_m^{-1}v$, the right hand side is $B i_0$.
The returned currents must satisfy both original equations.

Use $Z=1/(v^T i)$ and $Z_0=1/(v^T i_0)$. Reciprocity provides two
checks without estimating the difference of two large derivatives,

$$
\Delta Z=-Z Z_0\, m^T B i_0,\qquad
\frac{dZ}{dy}=-2 Z^2 m^T \frac{dB}{dy}i.
$$

The factor two accounts for both directions of propagation. A centered
displacement checks the slope. At zero contrast, compare the integral
of the squared interpolated bare field with the sum of squares of cell
averages. They approach one another as the cell size decreases. The
centered contrast check targets the latter because that is the exact
derivative of the discrete equations.

## Verifying fields and heat

The radiated field includes both the wire currents and all voxel
moments. The far transform of each cubic pulse has one sinc factor
per axis. A plane wave from the observation direction excites both
the wire and the wall with the drive disabled. The receive check
compares its port current against the transmitted field in both
polarizations.

The heat integral is
$-\tfrac12\operatorname{Im}(\alpha)\operatorname{Im}(\chi)
\sum_\ell |E_\ell|^2$. A local check compares this with the work
$\tfrac12\operatorname{Re}[(B i)^H m]$ minus the wall's scattered
power. A global check integrates the squared magnitude of the
**combined** far field over the sphere, divides by $2\eta$, adds
heat and compares the result with accepted power. Both use peak
phasors. Neither check can establish mesh convergence alone.

## Adding soil

The [second protocol](soil-protocol.md) retains both loaded and bare
systems above a lossy plane. The [spatial Sommerfeld reaction](../reference/method.md)
is evaluated between current moments with the **impedance** sign.
There is no singular field on reflection because even the lowest
pieces of wire are separated from their images.

Let $R_{mm}$ denote the reflected metal reaction in the original
wire basis. Use $D$ for the reflected wall-by-wire impedance at a
small set of wall interpolation nodes and $H$ for the node-by-node
wall reaction through soil. If $T$ averages this interpolant onto the
cells, the [ground-coupled equations](soil.py) use

$$
Z_m\leftarrow Z_m+R_{mm},\qquad
B\leftarrow B-TD,\qquad
G\leftarrow G-\alpha T H T^T .
$$

This includes the wall influencing itself via the ground. Both the
volume material grid and its reflected interpolation nodes translate
together. A horizontal displacement leaves $T$ and $H$ unchanged
and replaces the free-space derivative of $B$ by $B_y-TD_y$.
The reception calculation includes both the incident plane wave and
its Fresnel reflection.

For [sky and downward power](../reference/radiation.py), combine the
metal and wall current moments before integrating. Separate the
propagating and evanescent parts of power transmitted into the soil.
Their sum plus sky radiation and the internal dielectric loss must
account for all accepted work. The local work comparison likewise
subtracts both upward and downward flux caused by the wall moments
alone.
