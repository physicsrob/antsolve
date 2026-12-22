# Diameter changes in telescoping elements

[Telescoping element results](../../experiments/physics/tube/README.md)

**Measure the effect of the shoulder before changing Antsolve.** Where a
thicker tube meets a thinner one, the exposed ring of metal can carry
radial current and store charge. The open question for a Yagi designer is
how much this changes the required cut length. A substantial error in the
electric field at the rim could coexist with a good resonance prediction.

## What we know

Antsolve's [sinusoidal basis](../../antsolve/solvers/sinusoidal.py#L97)
conserves total wire current and ties the slopes across a junction using
logarithmic radius factors. A [common potential](../../antsolve/solvers/integrals/assembly.py#L206)
cancels spurious endpoint charges before reciprocal averaging. The
[cylindrical correction](../../antsolve/solvers/integrals/cylinder.py#L16)
integrates the local static interaction between coaxial rings. There is
no radial current path across the shoulder. [Local grading](../../antsolve/solvers/ends.py#L16)
responds to bends, branches and free ends. A straight step alone gets
no extra cuts.

The [54 recorded checks](../../tests/test_solver_default.py#L179) establish
reciprocity and power balance. On the [high-taper dipole](../../compatibility/validation/protocol.py#L26)
at 14.175 MHz, with a fixed 203.2 mm drive, the
[reactance](../../experiments/solvers/default/evidence/steps.csv) changes
from −14.02 to −14.07 Ω going from 51 to 153 segments. Narrowing the drive
by a factor of three on that same fine mesh gives −14.94 Ω. The feed
definition can easily obscure a small step effect. Absolute impedance
accuracy remains untested here.

[Burke's NEC-4 theory, p. 5](https://kirkmcd.princeton.edu/examples/NEC_Manuals/NEC4TheoryMan.pdf#page=13)
describes moving the current to the surface and testing on axis. NEC-4
also solves an [auxiliary junction problem](https://kirkmcd.princeton.edu/examples/NEC_Manuals/NEC4TheoryMan.pdf#page=27)
for relative charge densities. A separate
[straight-wire experiment, p. 30](https://kirkmcd.princeton.edu/examples/NEC_Manuals/NEC4TheoryMan.pdf#page=38)
allowed charge on the annulus and reduced oscillations. General junctions
prevented its inclusion. [NEC-5 §2.1](https://www.scribd.com/document/628476707/NEC5-Validation-Manual-092419)
integrates the static kernel around the cylinder and approximates the
propagation remainder. That improvement alone supplies no shoulder geometry.

## A decisive comparison

1. Start with the [300 MHz single-step dipole](../../experiments/solvers/validation/step.py#L21).
   Use a 0.5 m perfectly conducting tube with open ends in free space,
   2 mm radius on the left and 1 mm on the right. Put the step 1/12 m
   right of center, after interval 14 of 21. Keep the
   uniform 1 V drive over the central 0.5/21 m and measure average current
   there. Hold back the steps after intervals 11 and 19 and both public
   tapers for prediction.
2. Independently solve the axisymmetric electric field integral equation
   on the entire profile, including the annulus. Only the azimuthally
   constant mode is excited. Expand total current along the profile in
   continuous linear functions, integrate the angular Green function with
   its full phase and grade toward both corners. Check the uniform limit
   against the [spectral cylinder](../../experiments/galerkin/reference.md).
   For the sharp outer edge, verify charge scales locally as distance
   raised to $-1/3$, as in [Davidson and Wilton, Figs. 2–4](https://doi.org/10.1109/OJAP.2026.3707315).
   They also explain why an electrically small step often permits a useful
   continuous wire current approximation.
3. Repeat that calculation omitting the annulus, tying the two total
   currents and suppressing the artificial endpoint charges. This
   isolates the shoulder effect with the same cylindrical kernel.
   Refine each model separately. Compare complex impedance, the first
   zero of reactance and exterior fields 4 and 10 mm from the axis
   in the step plane. Reproject the same wire current on
   rings to isolate error in the [line field](../../antsolve/kernels/exterior.py#L102).
   Compare radius and step-position gradients on fixed meshes with
   centered differences of the independent solution. Keep the step clear
   of the drive while differentiating.

## Decision and limits

Proposed targets are 1% in complex impedance and 0.2% in resonant frequency,
with reference movement below one tenth of each target. If both pass,
retain the wire model for tuning. Report near-field errors separately.
If local refinement fails, first relax the slope constraint at the step.
Only pursue a resolved annulus if the paired calculation implicates it.
Enforce $I_\mathrm{in}-I_\mathrm{out}=j\omega Q$
for charge $Q$ on the shoulder with $e^{j\omega t}$. Require improvement
on the withheld geometries. Check one-sided derivatives as the annulus
collapses at equal radii.

The axisymmetric study is moderate work. Branches and complete Yagis
break symmetry and require a harder three-dimensional surface comparison.
For the [unequal three-way junction](../../tests/test_solver_radii_weak.py#L14),
mesh the exposed boundary of the union of the three cylinders and compare
transfer admittance between arms. The existing test checks quadrature
of the reduced equation.

[Yim's 27–31 MHz measurements, Table 8](https://upload.wikimedia.org/wikipedia/commons/f/f1/An_experimental_and_computer_modeling_study_of_stepped_radius_monopole_antennas._%28IA_experimentalcomp00yimj%29.pdf#page=50)
offer a later physical check. Model the finite ground plane and bound the
effects of clamps, supports and feed calibration before attributing a
discrepancy to the shoulder.
