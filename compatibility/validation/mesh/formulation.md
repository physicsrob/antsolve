# Making wire solutions less sensitive to the mesh

**Research question.** How much does the way a solver enforces the electric boundary condition along a wire affect sensitivity to the mesh? Hold the antenna, drive interval, current basis and cuts fixed for the comparison. A new rule for placing cuts could hide the effect we want to measure.

The [completed experiment](../../../experiments/galerkin/README.md) isolates the testing method, then varies the end condition, current functions and kernel. It includes independent straight-wire references and a [local power check on the doublet](../../../experiments/galerkin/flux.md). The installed backend retains the historical calculation.

## Evidence for changing the testing method

NEC-2 enforces an axial electric field condition at segment centers. A solution can satisfy those equations closely while the field varies substantially between centers. On our [straight dipole with fourfold passive refinement](drive.md), the 1 V drive occupied the same interval as before. The far field was short by 399.957 µW. In the [work integral](theory.md#what-the-integrals-show), field variation between test points contributed −396.675 µW. Substituting an average for the center current in the port measurement alone accounts for only −3.314 µW. This decomposition evaluates a given current. Changing the equations will change the current too.

G. J. Burke's *NEC-5 Validation Manual*, LLNL-SM-791163 (2019), [local edition](../README.md), §1 and §2.2, provides an unusually close control. NEC-4 matches the field at points. NEC-5 approximates field integrals between neighboring element centers using vector and scalar potentials. A voltage drop across an interval can be sensitive to the field between samples even if the center value looks right.

* Compare figures 2.2.8 and 2.2.13, printed pp. 15 and 17, PDF pp. 17 and 19. For a 0.475λ dipole of radius 10⁻⁶λ, at a source-region to neighboring length ratio of 0.1, the plotted power-balance error is of order 10⁻¹ for NEC-4's single short source segment and below 10⁻⁴ for NEC-5's two short central segments. These are approximate graph readings. Figures 2.2.7 and 2.2.12 show the input admittance.
* This comparison changes the drive placement, kernel and basis as well as the testing method. It compares NEC-4 with NEC-5. It cannot isolate a cause in NEC-2. Section 2.3 also shows advantages of NEC-4's sinusoidal expansion near resonance.

## Which parts of the formulation can change?

| Choice | Relevant evidence | Limit on the inference |
| --- | --- | --- |
| Test the field equation by integrating it against the same functions used to represent current (Galerkin testing). | [Rynne (2000)](https://doi.org/10.1023/A:1018956800300) proves convergence results for a straight wire with incident excitation. [Kolundžija and Petrović (2005)](https://doi.org/10.1109/TAP.2005.851857) give conditions for exact discrete power conservation in radiation problems. | The current representation, kernel, field evaluation and excitation must be consistent. A pointwise model with a different test rule has no automatic guarantee. Burke's path-integral approximation is a distinct choice. |
| Represent the physical port and compute admittance consistently with the excitation. | [Cui and Chew (2000)](https://doi.org/10.1109/8.843661) combine surface testing, a wire feed model and variational admittance. [Lo et al. (2011)](https://files01.core.ac.uk/download/37962806.pdf) derive a finite-width gap model. | Lo et al.'s convergence plot varies solver iterations. It gives no mesh convergence rate. Keep the port reference plane, voltage and physical width fixed across meshes. |
| Improve the interaction between short wire sections. | [Fikioris and Wu (2001)](https://doi.org/10.1109/8.918612) analyze a reduced-kernel Hallén equation with a delta source that has no solution. [Werner (1998)](https://doi.org/10.1109/8.662656) shows improved convergence with a cylindrical kernel when segment length relative to radius becomes small. | This failure depends on the integral equation and excitation. In the [162% doublet](../evidence/doublet.nec) even the shortest segment is 50 wire radii long. The feed and adjoining wires differ in segment length by 40×. Test these two ratios independently. |
| Increase current approximation order on smooth spans and shorten elements at localized features. | [Hemker and Lahaye (2008), §§3–4](https://ir.cwi.nl/pub/26564/CMAM1111.pdf) use an exact-kernel formulation with local choices between shorter elements and higher polynomial degree. Their transmitting example resolves the boundaries of a finite driven gap and the wire tips. | They study straight and smoothly curved wires. A hard bend or branching junction needs separate validation. A cylindrical kernel still assumes a particular distribution of current around the circumference. |

## Why the testing method matters for power

Let $r(s)$ be the axial field residual, including the impressed field, and write the trial current as $I_h(s) = \sum_n c_n f_n(s)$. Point matching enforces $r(s_m) = 0$ at selected points. Galerkin testing with a conjugated product enforces $\int f_m^* r\,ds = 0$ for every current basis function. Multiply those equations by $c_m^*$ and sum to get

$$
\int I_h^*(s) r(s)\,ds = 0.
$$

With exact integration this cancels the global residual work in the chosen wire equation. It still permits local errors of opposite sign. Equating that work to physical input and far-field power also requires consistent port and radiation operators. The [NEC-2 decomposition](theory.md#an-accounting-identity-in-watts) separates those terms. Simply averaging the reported feed current after solving leaves the original testing equations in place.

## How to tell whether it helped

1. **Separate the interventions.** Compare point matching with integrated testing on the same trial currents, using accurate quadrature for self and adjacent interactions. Project the same impressed field into each test space. Record both the historical port measurement and the current obtained from the work of the impressed field. Then vary the kernel independently where feasible.
2. **Use existing controls.** Start with the [24, 32 and 37 segments per arm](../../../docs/wire-review.md#when-does-a-small-change-mislead) and three equal pieces on the drive. Move boundaries at fixed count. Repeat on a single bend and on the doublet, changing the cuts at the shack and at the arms independently. The [doublet work terms](theory.md#what-the-integrals-show) show why a feed-only fix could miss a large error at the opposite end.
3. **Check accuracy as well as spread.** Record signed changes in resistance, reactance, complex fields and gain at fixed frequencies. Include resonance and antiresonance. Compare with a separately refined conducting-surface model or measurements with a specified feed. Report unknowns and cost. A smaller spread can accompany a stable bias.
4. **Keep the power test independent.** Integrate both far-field polarizations in lossless free space. Where the discrete equations conserve power by construction, a mismatch still detects inconsistent assembly or field evaluation. A match can occur on a coarse mesh with wrong impedance. Probe tangential fields at locations outside the testing set and away from idealized singularities as an additional check.
