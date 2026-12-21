# Independent transverse check

Freeze these synthetic cases and criteria before exchanging predictions.
Each row gives two infinite parallel PEC cylinders in air. Both jackets
are concentric, isotropic and nonmagnetic. A bare core has $a=b$.
The columns give metal radius $a$, outside radius $b$, relative
permittivity $e$ and axis spacing $D$. Multiply **all lengths in the table
by 0.001** for metres.

| Case | $a_1$ | $b_1$ | $e_1$ | $a_2$ | $b_2$ | $e_2$ | $D$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| bare | 0.5 | 0.5 | 1 | 0.8 | 0.8 | 1 | 3.00 |
| equal | 0.5 | 1.0 | 2.3 | 0.5 | 1.0 | 2.3 | 2.20 |
| one | 0.6 | 1.1 | 3.1−0.08j | 0.8 | 0.8 | 1 | 2.80 |
| unequal | 0.5 | 1.0 | 2.3−0.04j | 0.8 | 1.3 | 4−0.16j | 2.40 |
| far | 0.5 | 1.0 | 2.3−0.04j | 0.8 | 1.3 | 4−0.16j | 5.00 |
| close | 0.5 | 1.0 | 12−0.3j | 0.8 | 1.3 | 2.3−0.04j | 2.32 |

Solve the two-dimensional electrostatic transmission problem with complex
permittivity. Use $e^{+j\omega t}$ with $f=10^7$ Hz and $\omega=2\pi f$.
The two potentials are $+1$ and $-1$ V peak. Match the project's constants
$c=2\pi/(6.283185308/299800000)$ m/s, $\eta=376.73$ Ω and
$\epsilon_0=1/(\eta c)$ F/m.

## Comparison

Use the finite-element solution as the denominator in relative errors.
Use the modulus for complex quantities. The six case names are the row
keys in both results files. Store complex columns as `name_re`, `name_im`
in SI units.

| Column | Definition | Maximum relative error |
|---|---|---:|
| C | Charge per metre on core 1 divided by 2 V, F/m | 0.01% |
| Z0 | $\sqrt{L/C}$, Ω | 0.01% |
| gamma | $j\omega\sqrt{LC}$, 1/m | 0.01% |
| G | $-\omega\,\mathrm{Im}\,C$, S/m | 0.1% |
| H1, H2 | Separate time-average dielectric heat, W/m | 0.1% |
| dD | $\partial C/\partial D$ at fixed radii, F/m² | 0.1% |
| deps1 | $\partial C/\partial\mathrm{Re}\,e_1$ at fixed loss, F/m | 0.1% |

Set $L=1/(c^2 C_{\rm air})$ with both jackets replaced by air and
take the principal square roots. For exact zeros use absolute tolerances
$10^{-13}$ S/m for G, $2\times10^{-13}$ W/m for each heat and
$10^{-21}$ F/m for deps1 on bare. Include both slopes on unequal.
Report other slopes where available. Do not count a missing slope as
an agreement.

## Reference acceptance

Use conforming finite elements with bipolar coordinates outside the two
outer radii, matched to a log-polar mesh in each jacket. Increase both
polynomial order and spatial resolution. Require the final refinement
change to fall within a tenth of each comparison tolerance. Check charge
neutrality, electric energy and total heat against terminal reactions,
with relative tolerance $10^{-8}$ and the zero tolerances above.
Also check the closed-form bare solution, including transparent jackets,
and test the variational slopes by re-solving perturbed geometries and
materials. Retain data from each refinement.

Freeze the finite-element records and angular solver records in separate
commits before comparing them. This tests numerical agreement for one
transverse model. It cannot establish longitudinal propagation accuracy
in a finite antenna or agreement with measurement.
