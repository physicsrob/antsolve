# Insulation from one tip of a doublet to the other

[Run the example](../../docs/insulated-doublet.md) to change the jacket
on a 7.1 MHz antenna, including its ladder line, with the same copper,
wall and soil. The question behind these studies is how much of the
field inside half a millimetre of plastic a three-dimensional simulation
needs to resolve.

There are two ways a plausible answer can be misleading. In a dipole
close to resonance, neglecting the cut ends of the insulation and
neglecting propagation in the material each produce about half an ohm
of error with opposite signs. On the complete doublet, the wall shifts
an impedance of hundreds of ohms by less than half an ohm. Agreement
in the whole impedance can hide a large error in the shift.

## Tests of different parts of the calculation

| Question | Comparison | What remains in common |
| --- | --- | --- |
| Is the model accurate on a driven tube? | [Three dipoles](axial/README.md) against a field solution through the plastic. Check the change in complex impedance, heat, broadside field and material derivative. | Physical geometry, metal and drive |
| How far can the electrical radius increase? | [Straight and circular Maxwell controls](periodic/README.md) up to an electrical radius of 0.08999. | Same tube, jacket and drive |
| What moves the zero of reactance? | Resolve the [radial profiles](radial/README.md), [end charges](endfaces/README.md) and [wave effects](dynamic/README.md) separately. | A continuous voltage span and flush rims |
| Why is a small error left? | [Separate the vector reactions](reaction/README.md) and let the polarization profile respond to the axial field. | Same wide dipole and current basis |
| Can two insulated wires interact? | Compare [two very close conductors](close/README.md) with an independent transverse solution. Infer [propagation and line impedance](line/README.md) from standing waves on finite lines. | Circular cross section and constitutive law |
| How much does the projection change the fields? | [Direct volume integration](projection/README.md) at the wall, in the sky and close to the wire. | The same solution for the metal and polarization currents |
| Does the coating see the applied field? | Compare slopes as insulation replaces air with integrals of the uncoated fields [in free space](born/README.md) and [beside the wall over soil](siteborn/README.md). | Bare currents. This tests the first derivative at air. |
| How much does the drive matter? | [Halve the driven length](feed/README.md) and independently change the panels on the bridge. | Ideal impressed field |
| What changed when we added the wall? | [Compare the full site](site/README.md) with a [volume calculation](volume/README.md). Resolve the shift, heat, motion derivative and leg currents. | Wire, jacket and soil properties |
| Do the right currents heat the copper? | [Solve directly for both currents](volume/copper.md) with the volume wall and integrate conductor work on the metal. | The local surface impedance model and jacket basis |
| Could a bench experiment falsify this? | [Measure four configurations](bench/README.md) to separate insulation, wall and their interaction. | Proposed experiment. No data yet. |

The [straight dipole](../../docs/insulation.md) and
[uniform pair](../../docs/line-parameters.md) interfaces can solve
special geometries directly. These studies use them as independent
controls on the model for [routed wires](../../docs/assemblies.md).

## Charge in a curved jacket

Use peak phasors with $e^{j\omega t}$, free-space wavenumber $k$ and
wave impedance $\eta_0$. Let $a$ be the metal radius and $b$ the outer
radius. Inside each homogeneous annulus define $P$ as the **polarization
current density divided by $k$**. Thus $P=j\chi E/\eta_0$ with
$\chi=\epsilon_r-1$. The solver represents a field $y$ such that
$P=\chi y$, preserving the derivative even when the material becomes air.

In a homogeneous region without free charge the divergence of $P$ is
zero. The distributional divergence of that field extended by zero
outside is its *negative* outward trace. We need its magnitude throughout
the plastic for heat, but only the trace for the charge potential.
This lets a very thin shell share a mesh along the conductor.

Along a smooth centreline use arc length $s$, local polar coordinates
$(r,\phi)$ and a parallel transported frame. With radial unit vector
$\mathbf n$, curvature vector $\boldsymbol\kappa$ and
$h=1-r\boldsymbol\kappa\cdot\mathbf n$, the volume measure is
$hr\,dr\,d\phi\,ds$. One [interior field](../../antsolve/solvers/joint/_polarization.py)
has the form

$$
2\pi rh(P_r,P_\phi)=(f-a\alpha\,\partial_s w,\ g),\qquad
2\pi rP_s=a\,\partial_r\alpha\,w,\qquad
\partial_\phi g=-\partial_{\log r} f.
$$

The three derivatives in the divergence cancel. Use
$\alpha=(r^2-a^2)/(b^2-a^2)$ and continuous axial flux $w$.
The mean radial flux in $f$ is independent of $r$. Higher angular
harmonics interpolate their two radial traces with the harmonic
solutions in $\log r$. This gives the exact transverse profiles in
the [straight static limit](principle/README.md). Near a feed or open
end, a single profile is inadequate.

* Add six mean axial profiles, each with its compensating radial
  current. Their primitives vanish on both cylinders. At fixed
  boundary charges we minimize $\int P\cdot P\,dV$ over the internal
  coefficients. The resulting real Gram matrix is $M$.
* Retain seven mean fluxes at **each** open end. Their normal components
  make charge on the plastic annuli. The metal has open rims and no
  conducting end disks. The volume basis conserves charge over both
  cylinders and both annuli together.
* On a [closed loop](../../docs/assemblies.md#close-a-loop-of-round-wire)
  identify the first and last axial fluxes for every profile before
  minimizing the material energy. The opposite normal traces cancel.
  There are no end faces. A circulating axial flux can contribute
  current through every ring without generating charge. The projected
  metal current and the local magnetic reactions share that same ring.
* Use $T$ for the outward trace of the retained coefficients $p$.
  The [sheet integrations](../../antsolve/solvers/joint/_sheets.py)
  compute $G$ with kernel $\cos(kR)/(4\pi R)$ between these shapes
  and the free charge on every metal. This is the **real part** of
  the outgoing scalar kernel. The outgoing current operator already
  supplies radiation. [Independent cylinder moments](analytic/README.md)
  check the singular static part.

## Two currents in the same metal basis

Let $J$ denote the physical conductor coefficients. The existing
exterior solver sees $h_e=J+Wp$, where
[$W$](../../antsolve/solvers/joint/_projected.py) represents the leading
current moments of $kP$ on each metal tube. The wall sees this combined
current, and the reaction of both wall currents returns to it. Using
only the electric current on a dielectric boundary as physical charge
would give [spurious polarization even in air](transmission/README.md).

The projection retains the axial mean. For angular order at least one
it also matches the transverse dipole and the first axial angular
moments, accounting for the rotating tangent on curved end panels.
A projected end flux must vanish at the open metal rim. We replace a
straight end hat by $3/4$ of the adjacent quadratic bubble, which has
the same integral. On an arc, a first harmonic supplies the transverse
part of this integral. Order zero cannot capture that part on a curved
rim. Higher harmonics still enter the direct charge reactions.

If $FJ$ embeds the metal divergence divided by $k$ on all charge
surfaces, the actual normalized divergence is

$$
FJ-Tp=F h_e-Cp,\qquad C=T+FW.
$$

Replace the reactive scalar reaction of $F h_e$ by the one for this
distribution. This restores the field of the separated inner and
outer charges in direct interactions. The projection alone could not
represent that field.

### Local magnetic reactions

Two terms from the vector potential matter in the thin-layer limit.
Both use the leading, locally straight cylinder fields.

1. The vector potential of the mean axial metal current drops by
   $\log(r/a)/(2\pi)$ per unit current from the wire to radius $r$.
   Average over a uniform axial current in the annulus. For the first
   harmonic use the $a/r$ falloff and the projected first moment.
   With $d=b/a$ the axial mass coefficients of $\Lambda$ are
   $[\log d/(1-d^{-2})-1/2]/(2\pi)$ and
   $[1-3/(1+d+d^2)]/(8\pi)$ respectively.
   The mutual correction is $-2J^T\Lambda Wp$.
2. A mean radial polarization current has zero projected current.
   Its magnetic reaction is finite. Integrate $1/(4\pi R)$ along
   the cylinder and average against the dot product of radial
   directions. The constant part cancels and the first harmonic gives
   $\min(r,r')/[4\pi\max(r,r')]$. The matrix $Q$ uses this kernel
   times $k^2$ on the interpolation $(1-\alpha)u+\alpha v$ of the
   two signed radial fluxes. For uniform flux the radial integral
   without $k^2/(4\pi)$ is $(b^2-a^2)/2-a^2\log(b/a)$.
   [The test](../../tests/joint/test_projected.py) also checks the
   derivative with respect to $b$.

These are local approximations to part of the vector potential. They
do not integrate every current pair in the volume. Strong axial
variation at a feed, a small radius of curvature and a very close
external object can expose the terms left out.

## Elimination, drive and work

Write $A=j\eta_0 k$. Let $R_m$ be the complex series matrix for
conductor loss and internal inductance. The exterior operator already
includes it on $h_e$. Its reaction must be $J^T R_m J$, and the drive
$f$ does work on $J$. With these two substitutions the
[polarization blocks](../../antsolve/solvers/joint/_jacket.py) are

$$
U=F^TGC-\Lambda W-R_m W/A,\qquad
B=C^TGC-2W^T\Lambda W-Q-W^TR_mW/A.
$$

The metal equations acquire $AUp$ on the left. On the material rows
solve, with $\chi$ diagonal by body,

$$
(M+B\chi)y=U^T h_e + W^T f/A,\qquad p=\chi y.
$$

The drive-dependent term follows from $f^TJ=f^Th_e-f^TWp$. Omitting
it changes the answer even on a perfectly conducting wire. Eliminate
the jackets together, applying the resulting correction to every
metal block and every drive column. Solve the usual system with
ground and detached solids, then recover $J=h_e-Wp$.

All transposes above are ordinary transposes. Power uses complex
conjugation. For each jacket the average heat is
$-\eta_0 k\,\Im(\chi)y^H M y/2$. A terminal and a ring cut measure
$J$. Exterior fields, ground and the wall use $h_e$. A power balance
is a check on this division of work. It cannot establish that a local
field or a small difference is accurate.

## Replay

From the checkout, `make check-sleeve-evidence PY=python` tests the
saved comparisons with the standard library. `make test-sleeve PY=python`
runs the numerical unit tests with PyTorch, NumPy, SciPy and a C++17
compiler. The [surface tests](../../tests/joint) also exercise the
public API, matrix limits, native derivatives, power and reciprocity.
Each study above includes its own instructions for recomputing the
records. Keep one BLAS and OpenMP thread per worker for these cases.
