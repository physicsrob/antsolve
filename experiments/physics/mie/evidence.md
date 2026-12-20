# Dielectric sphere benchmarks

See [the experiment](README.md) for units, geometry, methods and limitations.

## Point moments at twice the sphere radius

Values use 64 multipole degrees. Powers use 24 and a 1 A·m peak source.

| εr and orientation | ΔZ (Ω/m²) | ∂d (Ω/m³) | ∂εr (Ω/m²) | Radiated (W) | Absorbed (W) |
| --- | ---: | ---: | ---: | ---: | ---: |
| 2 radial | 263.8725096763+64.4024456495j | -6556.1531776575-6863.5353348500j | 207.6564433849+11.8822164020j | 1131.243616688 | 0.000000000 |
| 2 tangential | -96.8424217088+93.2542841450j | 1706.4953791176-541.4674900495j | -60.9703870346+90.0604879364j | 950.886150996 | 0.000000000 |
| 4-0.2j radial | 531.1130088665-3.9942199205j | -15330.2618867460-10613.8649354270j | 85.7552126561-36.4152856982j | 1248.934282852 | 15.929583432 |
| 4-0.2j tangential | -109.4251466375+231.1103931586j | 2836.8908706309-2548.6090898723j | 26.1859068859+41.6974150898j | 930.011434886 | 14.583353646 |

Absolute discrepancies with unscaled interface and field calculations

| Case | ΔZ (Ω/m²) | ∂d (Ω/m³) | ∂εr (Ω/m²) | Power (W) | Loss vs flux (W) |
| --- | ---: | ---: | ---: | ---: | ---: |
| 2 radial | 9.24e-13 | 5.27e-08 | 3.56e-11 | 2.50e-12 | 1.19e-13 |
| 2 tangential | 1.03e-13 | 2.51e-08 | 1.74e-11 | 1.36e-12 | 8.91e-13 |
| 4-0.2j radial | 9.26e-13 | 9.56e-08 | 1.29e-11 | 1.95e-12 | 1.53e-13 |
| 4-0.2j tangential | 2.97e-13 | 4.55e-08 | 6.22e-12 | 2.31e-12 | 6.96e-13 |

## Closing the air gap

Largest relative discrepancy across the two orientations against degree 4096, εr = 4−0.2j.

| d/a | Degree | ΔZ | ∂d | ∂εr |
| --- | ---: | ---: | ---: | ---: |
| 2.0 | 8 | 0.000136 | 0.000917 | 0.000107 |
| 2.0 | 16 | 6.01e-09 | 7.52e-08 | 4.64e-09 |
| 2.0 | 32 | 3.84e-15 | 3.8e-15 | 4.56e-15 |
| 1.25 | 16 | 0.0194 | 0.0503 | 0.0163 |
| 1.25 | 32 | 5.1e-05 | 0.00023 | 4.26e-05 |
| 1.25 | 64 | 1.16e-10 | 9.72e-10 | 9.64e-11 |
| 1.02 | 64 | 0.526 | 0.738 | 0.524 |
| 1.02 | 128 | 0.116 | 0.248 | 0.116 |
| 1.02 | 256 | 0.0024 | 0.00895 | 0.00239 |
| 1.02 | 512 | 3.43e-07 | 2.4e-06 | 3.41e-07 |
| 1.02 | 1024 | 2.6e-15 | 2.85e-14 | 2.44e-15 |

## Loaded open tube

256 even and 256 odd currents, spectral cutoff 16384, 768 axial nodes, 8 ring samples, 24 multipole degrees.
Bare input impedance 85.013128987+49.357646810j Ω. Extra digits are for reproducibility.

| εr | ΔZ (Ω) | Frozen current (Ω) | ∂εr (Ω) | ∂x center (Ω/m) |
| --- | ---: | ---: | ---: | ---: |
| 1 | 0.000000000+0.000000000j | 0.000000000+0.000000000j | 0.326834424+1.252709152j | -0.000000000+0.000000000j |
| 2 | 0.250502062+0.945408974j | 0.250161652+0.943484569j | 0.192201051+0.714295762j | 5.189195920+36.257405677j |
| 4-0.2j | 0.579434963+1.892293954j | 0.577499600+1.884654615j | 0.069420242+0.330041260j | 13.147044073+72.758651338j |

Power at 1 A peak feed current and absolute disagreements

| εr | Accepted (W) | Radiated (W) | Absorbed (W) | Power (W) | Loss vs flux (W) | ∂εr (Ω) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 42.506564494 | 42.506564494 | 0.000000000 | 5.68e-14 | 7.24e-16 | 2.56e-15 |
| 2 | 42.631815525 | 42.631815525 | 0.000000000 | 1.35e-13 | 4.81e-16 | 4.74e-16 |
| 4-0.2j | 42.796281975 | 42.752921550 | 0.043360425 | 9.21e-14 | 4.86e-17 | 7.24e-16 |

### Refinements for εr = 4−0.2j

One change at a time from the case above. Basis counts are per parity.

| Change | ΔZ (Ω) | Absolute ΔZ change (Ω) | Absolute ∂εr change (Ω) |
| --- | ---: | ---: | ---: |
| 16 modes | 0.573860698+1.890982419j | 0.00573 | 0.000983 |
| 32 modes | 0.578835498+1.892149851j | 0.000617 | 0.000106 |
| 64 modes | 0.579295620+1.892260486j | 0.000143 | 2.46e-05 |
| 128 modes | 0.579406795+1.892287190j | 2.9e-05 | 4.97e-06 |
| Cutoff 8192 | 0.579434962+1.892293950j | 4.87e-09 | 7.98e-10 |
| 576 axial nodes | 0.579434963+1.892293954j | 0 | 1.11e-16 |
| 4 ring samples | 0.579434972+1.892294014j | 6.04e-08 | 9.88e-09 |
| Centerline coupling | 0.579446127+1.892250169j | 4.52e-05 | 7.97e-06 |
| Degree 8 | 0.579434647+1.892291603j | 2.37e-06 | 3.33e-07 |
| Degree 16 | 0.579434963+1.892293954j | 1.71e-11 | 2.38e-12 |

### Check the sphere translation derivative

Re-solve at ±h along x, εr = 4−0.2j, 64 modes per parity, 192 axial nodes, 4 ring samples, degree 20.
Surface integral 13.141998081+72.756749598j Ω/m.

| h (mm) | Centered difference (Ω/m) | Relative discrepancy |
| --- | ---: | ---: |
| 1 | 13.145873602+72.786306119j | 0.000403 |
| 0.5 | 13.142966702+72.764136914j | 0.000101 |
| 0.25 | 13.142240220+72.758596313j | 2.52e-05 |
| 0.125 | 13.142058615+72.757211270j | 6.3e-06 |

## A closer sphere exposes missing wire feedback

Move the sphere center to x = −45 mm only. The air gap becomes 10.478 mm. Use εr = 4−0.2j, 128 modes per parity, cutoff 16384, 384 axial nodes, 8 ring samples, degree 48.
Material slope 0.12283648+1.26495439j Ω. Translation slope 60.7885509+423.7439534j Ω/m.
Radiated 43.069295544 W, absorbed 0.136378746 W at 1 A peak. Power residual 2.6e-13 W.

| Model or refinement | ΔZ (Ω) | Relative change |
| --- | ---: | ---: |
| Coupled | 1.398839831+7.285614288j | 0 |
| Linearized at εr = 1 | 3.126308115+14.163518624j | 0.956 |
| Frozen wire current | 1.351885826+7.032341751j | 0.0347 |
| Even wire currents only | 1.378198532+7.160095048j | 0.0171 |
| 64 modes per parity | 1.398432268+7.285458943j | 5.88e-05 |
| Degree 32 | 1.398839830+7.285614279j | 1.19e-09 |
| 288 axial nodes | 1.398839831+7.285614288j | 6.13e-15 |
| 4 ring samples | 1.398838921+7.285607646j | 9.04e-07 |
