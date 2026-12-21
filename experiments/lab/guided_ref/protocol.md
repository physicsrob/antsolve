# Independent bound-mode check

Use two infinitely long parallel PEC cores with centers at $(\pm0.5,0)$,
metal radius 0.12, jacket radius 0.24 and ambient air. Normalize lengths to
the 1 m axis spacing, take $k_0=0.15$ rad/m, $\mu_r=1$ everywhere and
phasors $e^{j\omega t-j\beta z}$. Use even $E_z$ and odd $H_z$ under
reflection across $y=0$.

| Case | Left relative permittivity | Right relative permittivity | Currents |
|---|---:|---:|---|
| equal | 2.3 | 2.3 | differential and common |
| unequal | 2.3 | 4 | differential and common |
| lossy | 2.3−0.04j | 4−0.16j | differential |

Compare $p=\beta/k_0$ and $I_2/I_1$ with currents both directed along
$+z$ from integrating $H_\theta$ on the respective metal surfaces.
The principal differential mode has opposite current signs in the lossless
case. The common mode has matching signs. Continue the unequal differential
mode to the lossy case. Use $-k_0\operatorname{Im}p$ for attenuation.

| Quantity | Between methods | Last independent refinement |
|---|---:|---:|
| $p$ | 1e−5 | 2e−6 |
| $I_2/I_1$ | 1e−3 | 2e−4 |
| Lossy attenuation | 1e−3 | 2e−4 |

Errors are relative to the magnitude of the fine collocation result.
Store `case,mode,p_re,p_im,ratio_re,ratio_im` in SI units. Freeze both
calculations before exchanging predictions.

Place fictitious sources outside each region of validity. Collocate PEC
and transmission boundary conditions in physical coordinates. Vary both
the number of points and the source radii. Check the boundaries between
collocation nodes, and test lossy attenuation independently using power
flow and dielectric heat. No finite antenna or port model is involved.
