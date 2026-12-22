# Round wires with dielectric jackets

[Finite and infinite jacket results](../../experiments/physics/jacket/README.md)

**First decision.** Can we predict the resonance shift of a coated dipole and
the propagation speed of a coated pair without resolving the jacket in 3D?
Start with an electrically thin, concentric, nonmagnetic jacket in air.
First check whether every charge distribution supported by a refined
wire mesh has nonnegative electrostatic energy.

## What the literature gives us

[Burke's NEC-3I](https://www.osti.gov/servlets/purl/5088865) introduced a
specialized model that entered [standard NEC-4](https://kirkmcd.princeton.edu/examples/NEC_Manuals/NEC4TheoryMan.pdf#page=9).
[Richmond and Newman](https://doi.org/10.1029/RS011i001p00013) approximate
jacket polarization from wire charge with no extra unknowns.
[Li, Drissi and Paladian, equations 23–30](https://doi.org/10.1007/BF03001875)
give a symmetric Galerkin correction. For metal radius $a$, outer radius
$b$, relative permittivity $\epsilon_r$ and $e^{j\omega t}$, the radial
field approximation gives

$$
\Delta Z_{mn}=
\frac{(\epsilon_r^{-1}-1)\log(b/a)}{2\pi j\omega\epsilon_0}
\int_{\rm coated} f'_m(s) f'_n(s)\,ds .
$$

Here $s$ is in metres and the real $f_n$ are current basis functions.
Continuity gives line charge $q=-I'/(j\omega)$. This explains why a
[distributed series load](../../antsolve/solvers/loading.py#L117), which
weights current itself, misses the spatial dependence. Antsolve's
[sinusoidal basis](../../antsolve/solvers/sinusoidal.py#L97) admits exact
derivative products after converting lengths from wavelengths.

## Why refinement matters

The following is a deduction for our solver. Hold $a$ fixed. Compress a
smooth, zero-net-charge profile into length $h$ while keeping
$\int |q|^2 ds=1$. The bare [static ring potential](../../antsolve/solvers/integrals/cylinder.py#L16)
has a logarithmic singularity. In common electrostatic units its energy
is bounded by $O((h/a)\log(a/h))$. For zero net charge the leading log
cancels. The local correction subtracts a **fixed**
amount when $\epsilon_r>1$. Eventually the combined electrostatic energy
turns negative. This probes a length scale where the radial approximation
has failed. It matters because [rim grading](../../antsolve/solvers/ends.py#L16)
already introduces cuts as short as 1/256 of a terminal child. A purely
reactive error can escape every real-power check.

## Proposed alternative for a straight uniform run

Keep the **axial wavelength dependence** of the static charge potential.
For each axial wavenumber $p$, solve an auxiliary electrostatic problem
for a unit line charge spread around a cylindrical sheet at $a$. Use air
inside the sheet and beyond $b$, dielectric in between. This extends the
bare ring kernel. The conductor boundary condition stays in the antenna
solve. Use the [cylindrical Fourier–Bessel construction](https://www.sciencedirect.com/science/article/pii/S0010465515003264)
with $I_0(|p|r)$ and $K_0(|p|r)$, regular at zero and decaying at infinity.
Match potential at both radii. The outward electric displacement jumps
by $1/(2\pi a)$ at $a$ and is continuous at $b$. For $p>0$, write $u$
for the annular solution satisfying
$\epsilon_r u'(b)/u(b)=-p K_1(pb)/K_0(pb)$. The sheet potential is

$$
\Phi(a)=\frac{1}{2\pi a\epsilon_0[pI_1(pa)/I_0(pa)-\epsilon_r u'(a)/u(a)]}.
$$

Subtract the bare potential at $a$ and apply the difference to charge only,
using the [overlap integrals](../../antsolve/solvers/integrals/cylinder.py#L67)
after separating current from derivative terms. Two checks follow directly.
As $p\to0$, the difference must approach
$(\epsilon_r^{-1}-1)\log(b/a)/(2\pi\epsilon_0)$.
For fixed $b>a$ and large $|p|$, the field sees a locally planar interface.
The coated-to-bare potential ratio must approach $2/(1+\epsilon_r)$.
A weighted average of bare ring potentials with radii $a,b$ and weights
$1/\epsilon_r,1-1/\epsilon_r$ passes the first check but generally fails
the second, giving $1/\epsilon_r+(1-1/\epsilon_r)a/b$. For $b=2a$
and $\epsilon_r=4$ this gives 0.625 versus 0.4. Extract the
high-frequency spatial tail analytically before inverse transformation.
The proposal omits dynamic polarization and end fringing.

## Experiments and limits

1. **Dipole.** Reproduce [Jiao et al., figure 7](https://engineering.purdue.edu/~djiao/publications/RadioSci_characteristics.pdf#page=6).
   The 203.2 mm antenna has 0.63 mm metal and 3.70 mm jacket diameters,
   with $\epsilon_r=2.3$. Compare both admittance components with measurements
   and the time-domain solution. Hold the feed span fixed while refining.
   Vary uncertain fixture dimensions separately. Reject persistent shifts
   outside measurement and fixture uncertainty.
2. **Feeder.** Keep both conductors explicit. Compare differential impedance
   and phase velocity against an independent 2D electrostatic capacitance
   solution in the quasi-TEM limit. Sweep centre spacing from $10b$ toward
   $2b$. [Mora et al.](https://summa.unm.edu/notes/AMEREM-EUROEM/EUROEM%202016%20Book%20of%20Abstracts.pdf#page=56)
   found similar radial approximations sensitive to spacing. Tight bundles
   need angular charge variation. A continuous web or periodic spacers need
   their own dielectric geometry.
3. **Loss and derivatives.** Recover bare wire for $b=a$ or $\epsilon_r=1$.
   For $\epsilon_r=\epsilon'_r-j\epsilon''_r$, compare dissipated work with
   an independent volume integral of $\omega\epsilon_0\epsilon''_r|E|^2/2$.
   Account for jacket heat even [without discrete loads](../../antsolve/solvers/design.py#L150).
   Require accepted power to equal radiation plus metal and dielectric heat.
   Extend the [power and derivative checks](../../tests/test_solver_load_laws.py#L253)
   to thickness, permittivity and loss tangent on fixed and refined meshes.

Difficulty is moderate for the straight prototype and high at terminations.
Keep [metal radius and source span](../../antsolve/design/physical.py#L58)
physical, check clearance at $b$, and leave the source bare. A stripped
end can change charge abruptly [as Burke discusses](https://kirkmcd.princeton.edu/examples/NEC_Manuals/NEC4TheoryMan.pdf#page=27).
Check the complete coupled energy there. Separate positive self-energies
alone cannot guarantee stability at that transition.
