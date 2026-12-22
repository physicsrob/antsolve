# Angular current and polygon controls

[Results](README.md)

## Change the currents while leaving the metal fixed

Two 40 mm long open tubes stand parallel to the $z$ axis in free space.
The vertices of each polygon are 1 mm from its axis. The axes are
2.2 mm apart and two vertices face across the 0.2 mm gap. Apply a
uniform axial rise of 1 V peak over the middle 4 mm of continuous metal
on each tube at 1.8 GHz. Compare equal and opposite voltage drives.

Use [the installed tube builder](../../../antsolve/solvers/joint/tube.py)
with 26 axial bands. On each panel the [lift](../../../antsolve/solvers/joint/modes.py)
keeps independent angular coefficients for flux across axial edges,
circumferential edges and diagonals. Order zero assigns identical
oriented flux to rotational copies of each edge. This includes a
current circulating around the band, with zero divergence.
Order $m$ retains the mean and both phases of every harmonic up to $m$.
At the highest order use the identity. On an even polygon the last
harmonic contributes one real column per edge family.

Let $A$ be the installed [metal operator](../../../antsolve/solvers/joint/metal.py)
and $C$ the [mutual block](../../../antsolve/solvers/joint/coupling.py)
mapping the left tube to the right. Define

$$
Z=\begin{bmatrix}A&C^T\\C&A\end{bmatrix},\qquad
P=\operatorname{diag}(P_m,P_m),\qquad
b=\begin{bmatrix}v\\\pm v\end{bmatrix},\qquad
i=P(P^T ZP)^{-1}P^T b.
$$

The two conductors have independent unknowns. Both drives use the
unit voltage test $v$ in the corresponding local frame. A half-turn
interchanges the two tubes. Their symmetry implies $C=C^T$ even
before we populate the reverse block. The [results](faceted.csv) retain
the measured fractional skew in $C$ and its derivative.

The observable $Y=b^T i/2$ in siemens averages the two port currents
after aligning their drive signs. Here $x$ is axis spacing divided by
the 2 mm diameter. Only the mutual block changes with $x$, so

$$
\frac{dY}{dx}=-i_\mathrm{right}^T\,\frac{dC}{dx}\,i_\mathrm{left}.
$$

These are ordinary transposes. The slope uses the analytical kernel
derivative with respect to translation multiplied by the diameter.
Local errors compare complex axial edge fluxes around the left tube
at $z=11$ mm, halfway from the upper feed edge to the open rim.
The facing ratio is the magnitude of the complex mean of the two
nearest sectors divided by the magnitude of the whole ring mean.

## A separate diagnostic with no wire ends

The [static comparison](section.csv) uses a differential pair extending
to infinity. Normalize lengths by the radius and divide the capacitance
per metre by $\pi\epsilon_0$. The [exact circular result](../../../research/physics/close-conductors.md#how-much-can-one-harmonic-recover)
is $c=1/\operatorname{acosh}(x)$. Vary the number of charge panels on
each straight side **without moving the polygon corners**. This isolates
the cross-section geometry from the line-charge representation. It
provides a separate scale for comparison with the finite pair.

For the [polygon calculation](section.py), give each panel uniform charge
with unknown total $q_i$ on the left and its negative on the opposite
panel. Let $A_{ij}$ be the mean log distance between left panels $i,j$,
and $B_{ij}$ the corresponding mean between opposite conductors.
The differential voltage has both conductors' contributions. From the
two-dimensional line-charge potential $-\ln(r)/(2\pi\epsilon_0)$,
set $K=B-A$ and solve

$$
K q=\mathbf 1,\qquad c=\mathbf 1^Tq,\qquad c_x=-q^T B_x q.
$$

On a panel pair write the difference of points as $z=d+at-bs$ in the
complex plane, with both parameters running from zero to one. A second
primitive of $\log z$ is $F(z)=z^2(\log z-3/2)/2$. Average $\ln |z|$
by taking the real part of

$$
\frac{F(d+a)+F(d-b)-F(d+a-b)-F(d)}{ab}.
$$

For the spacing derivative, differentiate this expression with the
same logarithm branch. On a single panel use $\ln|a|-3/2$. The code
checks a close pair of panels by direct quadrature and the derivative of
the full static solve by moving the conductors. The added cuts are
clustered near each corner.

## Checks on the assembly

The original disjoint kernel failed a half-turn check at a relative
threshold of $10^{-8}$ on the octagons. Either the interaction or its
derivative exceeded the threshold before the solve. The test revealed
a dependence on the order of testing for near pairs of equal radius.
After the quadrature began splitting both panels on ties, the largest
fractional skew of the mutual matrix was $2.84\times10^{-14}$ or lower,
and of the derivative $8.1\times10^{-15}$ or lower.

For reproducibility the finite calculations used the surface kernels
at commits `6b49ae5` (self interaction) and `7335b3b` (mutual). The
[solver study](study.py) calls the installed numerical operators
directly and combines the two independent driven tubes. Its linear
systems use SciPy for the comparison. The opt-in Antsolve solve takes a
single driven tube and restricts that tube alone. In the circular data
the unknown count applies per symmetry, while in the polygon data it
covers the entire pair.
