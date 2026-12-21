# A finite jacket in contact with a driven dipole

Freeze the following comparison before calculating the coated case.
Use the physical feed of the [surface study](../../assembly/feed/method.md)
and independent Maxwell equations on the air and dielectric boundaries.
Use no new finite-element predictions in selecting the resolution.

## One specified geometry

All dimensions are in mm. At 285 MHz the two solid, flat-ended PEC rods
occupy $r\le1$, $1\le |z|\le250$. Drive the gap with uniform axial
impressed current over $r<0.5$, $|z|<1$. Each jacket occupies
$1\le r\le1.5$, $3\le |z|\le245$. It touches the metal all along
the inner cylinder. The annular end faces meet air. Both jackets have
$\epsilon_r=2.3-j0.05$ and $\mu_r=1$. Air fills the remaining space.

Use $e^{j\omega t}$, $k=2\pi\,285/(299.8\,1000)$ rad/mm and
$\eta=376.73$ Ω. Find voltage by the negative work of the total electric
field against a unit source. Normalize the solution to 1 V peak with
zero phase.

## Outputs and targets

Compare complex quantities by magnitude of the difference divided by
magnitude of the integral prediction. Use the bare capped rods with
identical feed and no dielectric as the baseline.

| Quantity | Target |
| --- | ---: |
| Coated and bare input impedances (Ω) | 1% |
| Coated minus bare impedance (Ω) | 1% |
| Heat in both jackets (W) | 1% |
| Total radiation (W) | 1% |
| Broadside $F_z=\lim_{R\to\infty}R\exp(jkR)E_z(R\hat x)$ (V) | 1% |
| Complex impedance derivative for increasing real permittivity in both jackets at fixed loss (Ω per unit) | 3% |

Require a power residual below 0.1% of accepted power. Calculate
radiation from the combined far field, heat from the dielectric
reaction and check it separately using inward Poynting flux. Report
sensitivity to panel cuts, quadrature and material step size. Keep
the jacket mesh with $\epsilon_r=1$ as a transparency check. Retain
the first calculation and report any misses before interpreting the
refined comparison. Predictions will be committed before exchanging
numerical results.
