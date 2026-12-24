# The NEC-2 wire and patch system

A [surface model](surfaces.md) adds two tangential currents per patch. For `n` wire segments and `m` expanded patches the [mixed operator](../antsolve/kernels/mixed.py) is a complex matrix of order `n + 2m`. The same dense LU solve handles the whole system, including a surface alone under [plane-wave incidence](incident-kernel.md). A bare wire takes the original [wire path](numerics.md).

## Ordering and units

Rows are observations and columns are source coefficients. Wire indices come first. Each patch contributes source directions `(T1, T2)` and tests `−s(T2, T1)` with the orientation sign `s` from construction. A reflection changes that sign. Translation and rotation change the local frame and position as specified by the geometry cards. The kernel scales positions by the wavelength and areas by its square.

| Test | Wire source | Surface source |
| --- | --- | --- |
| Axial E at the wire center | CMWW with the connected wire basis, loading and contact correction | CMSW using UNERE, with direct contact terms from PCINT |
| Tangential H at the patch center | CMWS using HSFLD, with the wire basis mapped into its supported segments | CMSS using HINTG and a local jump of −½ and +½ on the paired diagonal |

The two off-diagonal blocks use different fields and tests. Inferring one by transposing the other would change the model. The implementation evaluates each block in tiles of observation rows. The wire part keeps NEC-2's constant, sine and cosine expansion. After reconstruction the wire current at the segment center uses the constant and cosine coefficients. The two tangential patch coefficients give the Cartesian vector `J₁ T1 + J₂ T2`. The [backend](backend.md) exposes wire currents in A and `solution.patch_currents` as an `(m, 3)` complex array in A/m.

## Contacts and images

A wire endpoint at an eligible patch center replaces that face with [four equal-area children](surfaces.md#contact-example). The joined wire sees the direct electric field integrated on the parent square using NEC-2's 10 × 10 midpoint rule. Eight projections interpolate the two tangent components on each of the four children. A ninth term multiplies the signed value of the wire basis at the connected end and corrects its diagonal. Reversing the wire changes the endpoint and sign. The remaining wire observations and the reflected images use the regular patch fields.

For finite ground, UNERE, HSFLD and HINTG retain the historical reflection rules even with `GN 2`. The wire electric interaction uses the [Sommerfeld correction](ground.md). FFLDS projects the sum of phased patch currents onto the two transverse directions and combines that field coherently with radiation from the wires. Near fields retain the [different magnetic conventions](ground.md#near-fields) of the two profiles. A [network](networks.md) acts on wire terminals and can reuse a factorization of the entire mixed structure.

The backend expands symmetry and factors in memory. The fixed report derives the storage notices from historical matrix sizes, including symmetric partitions. It identifies that emulation in its banner. It creates no Fortran scratch files. A different factorization order can change the least significant printed digits.

## Verification

[Thirteen unrounded solves](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/evidence/phase2/mixed.tsv) cover seven public Delaware designs and four attachment controls against the [January 1981 reconstruction](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/printed/README.md). The [trace replay](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/tests/test_mixed_trace.py) compares all four blocks, the drive, solution, wire and Cartesian patch currents and any requested complex far fields. Matrix and vector errors below are relative norms. The impedance difference is absolute.

| Quantity | Largest difference, rounded up |
| --- | ---: |
| Wire–wire block | 1.86 × 10⁻¹³ |
| Wire test, surface source | 7.30 × 10⁻¹⁶ |
| Surface test, wire source | 3.06 × 10⁻¹³ |
| Surface–surface block | 3.04 × 10⁻¹⁶ |
| Solved coefficients | 2.93 × 10⁻¹² |
| Cartesian surface currents | 2.92 × 10⁻¹² |
| Complex far field | 2.95 × 10⁻¹² |
| Feed impedance | 3.52 × 10⁻¹⁰ Ω |

The [public replay](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/docs/phase2.md) also checks three incident-wave Delaware decks, the guide's cylinder with two contacts and coupling, and a sphere with reflection symmetry. The [mixed controls](mixed-controls.md) change the network, ground and field observation independently. [Guide tests](../tests/test_manual_surfaces.py) check the two transformed structures and the fixed layout. The public score counts each complete program once.

The supported construction stops at 4,096 unknowns after all expansions. Ambiguous or multiple contacts on one segment, contact with an already subdivided child, `EK` on a patch connection and unsupported uses of active symmetry are rejected. Numerical Green's function files involve a different attachment scheme. They remain outside this direct solver. These checks establish agreement with historical calculations. They give no independent measure of the accuracy of the patch approximation.
