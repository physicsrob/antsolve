# Does the electrostatic pair predict the waves?

Take two infinite perfect conductors with centre separation $D=1$ in air,
at $x=\pm 1/2$. Each metal radius is 0.12 and both jackets reach 0.24.
Use isotropic nonmagnetic materials. Take $k_0 D=0.15$ and
$\exp(j\omega t-j\beta z)$. Choose $E_z$ even and $H_z$ odd about $y=0$.
Require decay at infinity. No imposed incident field or return path.

Compare two independent solutions of Maxwell's equations for the following
relative permittivities. Report the dimensionless propagation constant
$p=\beta/k_0$ and the ratio of the two net PEC currents $I_2/I_1$,
positive for the same direction of flow. Seek the mode with opposing
currents for all three cases and the mode with co-directed currents for
both lossless cases.

| Case | Left | Right |
|---|---:|---:|
| equal | 2.3 | 2.3 |
| unequal | 2.3 | 4 |
| lossy | 2.3 − 0.04j | 4 − 0.16j |

Use a cylindrical multipole expansion here and a separate collocation of
fictitious sources. Commit predictions independently before exchange.
Target relative differences below $10^{-5}$ on phase index and $10^{-3}$
on current ratio and nonzero attenuation. Target changes under resolution
refinement below one fifth of these limits.

Then compare the opposing-current mode with the transverse
approximation as frequency, asymmetry and spacing change. Track both phase
and loss. Keep model differences separate from numerical errors.
