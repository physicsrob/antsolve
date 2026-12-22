# Which parts of a bent wire need a surface model?

[Elbow and welded branch results](../../experiments/physics/bends/README.md)

**Test a reduced surface current on a specified bend, then on a welded branch.**
Keep ordinary sharp wire routes available. A centerline vertex alone cannot
tell us whether someone bent copper around a former or soldered three tubes
together.

## What the doublet tells us

Antsolve adds [cuts near corners and branches](../../antsolve/solvers/ends.py)
and links [axial currents](../../antsolve/solvers/sinusoidal.py) at shared
nodes. Further cuts leave current uniform around the wire. The
[rounded doublet](../../experiments/bends/methods.md#geometry-and-drive)
has a 14 m two-wire feeder, 50 mm spacing, 1 mm conductor radius and a 40 mm
voltage span on continuous metal. Rounding the bottom turns shortened that
span. Comparing its impedance to the sharp deck would conflate changes in
drive, geometry and current model.

At 7.1 MHz on unchanged round metal, adding the first angular harmonic
[everywhere](../../experiments/bends/sensitivity.md#restricting-the-solution)
shifted reactance by +100.0 mΩ. Enriching only the straight paired spans
gave +100.3 mΩ but reversed the sign of the resistance correction. Enriching
both ends alone gave +0.76 mΩ because their contributions nearly cancelled.
These small port shifts hide considerable local structure. On a separate
2 mm radius elbow, adding a second harmonic reduced a [lower bound on the
RMS tangential field](../../experiments/bends/boundary.md) from 4.31 to
0.83 V/m. Both results concern ideal conducting sheets in free space.

## Proposed reduction

Start from the [triangular surface equations](../../experiments/bends/rwg.py).
On each regular strip, project signed edge currents onto a mean and a sine
and cosine around each ring, retaining circumferential flow. Use the same
projection for testing and excitation. Keep every edge free inside a
[specified three-way weld](../../experiments/bends/facets.md#how-the-branches-meet).
Share each interface edge coefficient with both neighboring triangles.
Move the interface farther down each branch to check whether the restriction
distorts the current split. At displaced cuts around a finite junction,
the outgoing sum is $-j\omega Q$ for enclosed charge $Q$ and the
$e^{j\omega t}$ convention. Forcing that sum to zero would suppress charge
storage. The existing [sector projection](../../experiments/bends/sectors.py)
assumes intact rings and cannot span that seam.

[Dommisse et al.](https://research.chalmers.se/en/publication/541355)
give precedent for reducing triangle currents on thick wires. Their
[wideband study](https://research.chalmers.se/en/publication/552684)
identifies a specific hazard. Check that a closed circulation through the
reduced region can have exactly zero discrete divergence on every triangle.
Otherwise an artificial electric charge can dominate at low frequency.

## Independent checks and a stopping rule

For a small passive patch of perfect conductor, Faraday's law and the
[metal boundary condition](https://arxiv.org/pdf/1909.11772#page=4)
require zero time-varying magnetic flux. Evaluate

$$
\Phi_B = \int_S \mathbf B\cdot\mathbf n\,dS
       = \oint_{\partial S}\mathbf A\cdot d\boldsymbol\ell = 0 .
$$

Integrate the vector potential directly from the solved currents with
separate quadrature. Use several displaced patches on both flanks of the
elbow, clear of the drive. Avoid centering every patch on the mirror plane,
where cancellation can hide an error. Check convergence of the largest
$\omega|\Phi_B|$ in volts. This test misses curl-free electric errors, so
also retain tangential field probes and [displaced power boxes](../../experiments/bends/transition.md).

Compare against unrestricted currents on the *same* triangles, then check
the elbow against the [smooth tube](../../experiments/bends/README.md).
Reserve a 4 mm radius elbow and a 75° fan. Reject first order as sufficient
if the local residual stalls above integration uncertainty while higher
orders improve it, even if impedance agrees. Compare complex branch currents
at identical physical cuts.

The projection experiment is modest. Production integration is difficult.
Sharp seams, nearly touching triangles and changes in weld topology complicate
shape gradients. Freeze connectivity and retained modes while differentiating
bend radius. Compare with centered differences and recheck on a refined mesh.
For unequal arms, [arm interchange](../../experiments/bends/sensitivity.md#what-a-symmetric-objective-cannot-see)
must preserve impedance and reverse signed common current. A zero impedance
slope at symmetry can hide a first-order imbalance.
