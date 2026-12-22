# Currents on thin reflectors and closed metal bodies

[Disk benchmark](../../experiments/physics/disk/README.md) ·
[Driven reflector](../../experiments/physics/reflector/README.md) ·
[Close spacing](../../experiments/physics/clearance/README.md) ·
[Oblique wire at an edge](../../experiments/physics/offset/README.md) ·
[Closed sphere](../../experiments/physics/closed/README.md)

**Illuminate an isolated, perfectly conducting (PEC) disk in free space.**
Keep the wire solver out of the first experiment. A disk exposes
a specific error in the patch equation and has an independent solution for
both scattering and its derivative with respect to radius.

## What mesh refinement misses

At 300 MHz, [Antsolve's recorded radiated fraction](../../experiments/solvers/default/README.md#open-reflector)
rose from 56.47% to just 56.59% as a fixed flat reflector went from 64 to
576 patches. Removing it gave 100.003%.

[Antsolve](../../antsolve/solvers/surfaces.py#L79) still tests the magnetic
field at patch centers. For coplanar patches, the [field kernel](../../antsolve/kernels/mixed.py#L99)
crosses the in-plane displacement with an in-plane current. The result is
normal to the sheet. Every off-diagonal tangential magnetic test therefore
vanishes in free space. Only the [half jumps](../../antsolve/kernels/mixed.py#L201)
remain in the surface block. For a sheet alone under [plane-wave illumination](../../antsolve/kernels/incident.py#L70),
this gives $\mathbf J=2\mathbf n\times\mathbf H_\mathrm{inc}$ up to rounded
constants. Reversing every normal reverses the scattered field of an
unchanged physical object. Refining the mesh cannot supply the missing
interaction between patches.

For disk radius $a$, wavenumber $k$ and incident intensity $S_i$, let
$Q=P_\mathrm{scat}/(S_i\pi a^2)$. At normal incidence and large range $r$,
the uniform current gives
$|rE_s/E_i|\simeq ka^2\sin\theta/2$ for $ka\ll1$, with $\theta$ measured
from the current. Integrating the [far field](../../antsolve/kernels/mixed.py#L238)
gives $Q\sim 2(ka)^2/3$. The [independent disk series, §4.4](https://pure.tue.nl/ws/files/2315879/447139.pdf#page=56)
starts at $128(ka)^4/(27\pi^2)$. Halving a sufficiently small radius should
reduce $Q$ sixteenfold. The patch equation predicts only a fourfold drop.
These are analytical predictions awaiting a numerical check.

## Proposed surface equation

Use a single sheet current representing the jump in tangential magnetic
field across the two faces. Impose zero total tangential electric field by
Galerkin testing with [Rao–Wilton–Glisson functions](https://doi.org/10.1109/TAP.1982.1142818).
Each interior edge carries one signed current. Neighboring triangles
share that flux, and no current crosses a free rim. For $e^{j\omega t}$,
surface charge is $-\nabla_s\!\cdot\mathbf J/(j\omega)$. Integration by
parts gives the following electric field integral equation matrix for real
bases $f_m$, wave impedance $\eta$, and separation $R=|x-y|$.

$$
Z_{mn}=\frac{j\eta}{k}\iint
\left[k^2 f_m(x)\cdot f_n(y)-
(\nabla_s\cdot f_m)(x)(\nabla_s\cdot f_n)(y)\right]
\frac{e^{-jkR}}{4\pi R}\,dS_y\,dS_x .
$$

Grade triangles toward the rim to resolve [current crowding, Fig. 4](https://www.jpier.org/ac_api/download.php?id=06073102#page=26).
Preserve actual vertices before conversion to [Patch](../../antsolve/model.py#L17).
A center and area cannot recover arbitrary edges. Keep historical decks
with unspecified contours on the existing path.

The [triangle experiment](../../experiments/bends/rwg.py#L94) already has
signed edge incidence, a constant drive per triangle and [analytic source
moments](../../experiments/bends/rwg.cpp#L77). Integrate the incident phase
over each triangle. Cross-check self, common-edge and common-vertex entries
with [Taylor–Duffy reduction](https://arxiv.org/abs/1312.1703). Subdivide
close disjoint pairs until swapping test and source and doubling quadrature
order both leave the answer stable.
Extend the [arbitrary-current radiation check](../../experiments/bends/test_rwg.py#L159).
Test reciprocity before copying a transpose. Symmetry is built into the
experimental assembly.

## Decision tests and difficulty

* **Open sheet, moderate prototype effort.** Proposed targets at $ka=0.1,0.3,0.6$
  are 1% relative error in $Q$ and 2% in $dQ/da$ at fixed frequency against
  the tabulated series through $(ka)^{42}$. The current C++ and SciPy path
  lacks automatic derivatives. Differentiate a tensor prototype with fixed
  connectivity and quadrature choices, including the area normalization.
  Refine the polygon boundary independently of interior triangles. Reject a
  plateau outside tolerance even if integrated
  radiation equals extinction. At smaller $ka$, separate divergence-free and
  charge-carrying currents and [scale them independently](https://arxiv.org/abs/1803.08333)
  to reduce cancellation.
* **Closed bodies, high effort.** Sweep a sphere through the [guide's cavity
  resonance](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3a.pdf#page=151)
  near $ka=2.744$. Compare complex fields against the PEC Mie series and
  check interior field cancellation as the mesh changes. A spurious peak
  rules out general closed-body use. Test a [stabilized combined electric
  and magnetic equation](https://arxiv.org/abs/1903.08217) on closed
  components only.
* **Antenna follow-up.** Couple a separated wire by electric testing in both
  directions and repeat the reflector study. Welded contacts require a
  separate current-continuity treatment. Dense storage grows quadratically
  in interior edges, making local refinement important.
