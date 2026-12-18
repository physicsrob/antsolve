# Separating the open-end condition from the current basis

**The strongest straight-dipole result uses a zero-tip sinusoidal basis, cylindrical interactions and extra resolution at the open ends.** On all 14 tip-graded comparisons, its errors in impedance and both complex fields are smaller than those of the piecewise-linear cylinder on the same cuts. The linear impedance error is 2.48 to 7.68 times as large. The sinusoidal basis has one additional unknown per dipole.

This is an exploratory supplement. We chose it after seeing the [primary comparisons](protocol.md) and the sensitivity to open ends. We added the five other frequencies after the first results at 299.792458 and 550 MHz. The [independent spectral reference](reference.md) solves the same idealized open cylinder with a distributed drive. It supplies a numerical comparison for this geometry. Physical feed hardware and junctions remain outside the evidence.

## Which change helped?

The original comparison of NEC sinusoidal functions to piecewise-linear functions also changed the allowed tip current. Here we impose zero end current at **the same dimension** on the sinusoidal functions. All methods use the work port across the middle $0.5/21$ m of the 0.5 m dipole.

At 299.792458 MHz and 24 passive segments per arm, the reference is $85.01334+j49.35753$ Ω. The table gives **signed impedance error** in ohms. Both meshes have 51 segments, including three equal pieces across the fixed drive. The second places the cuts at quadratic distances from the open ends.

| Method in [rims.csv](evidence/rims.csv) | Tests, basis, ends and kernel | Uniform passive arms | Graded toward tips |
| --- | --- | ---: | ---: |
| `center` | Center, NEC, original, reduced | −1.012 − j0.441 | −4.469 − j0.983 |
| `galerkin` | Galerkin, NEC, original, reduced | +0.138 + j0.482 | +0.599 + j2.094 |
| `zero_center` | Center, sinusoidal, zero, reduced | −1.303 − j1.457 | −4.542 − j1.236 |
| `zero` | Galerkin, sinusoidal, zero, reduced | −0.281 − j0.982 | +0.506 + j1.773 |
| `zero_tube` | Galerkin, sinusoidal, zero, cylindrical | −0.402 − j1.393 | −0.028 − j0.075 |
| `linear` | Galerkin, linear, zero, reduced | −0.678 − j2.187 | +0.300 + j1.365 |
| `tube` | Galerkin, linear, zero, cylindrical | −0.763 − j2.470 | −0.170 − j0.253 |

* **Testing.** With NEC ends, changing from center to Galerkin reduces the 24-to-37 impedance movement from 2.612 to 0.371 Ω. With zero ends, the same comparison goes from 2.840 to 0.490 Ω. Moving the first passive cut next to the drive at count 24 moves the center-tested solutions by 3.350 and 3.324 Ω, respectively. The Galerkin movements are each about 0.001 Ω.
* **Ends.** At fixed Galerkin testing and reduced kernel, enforcing zero tips changes the sign of the uniform 24-arm bias. It increases the error there. At 64 per arm the same change reduces the error from 1.259 to 0.053 Ω. The latter is a crossing of the reference on this sequence. With graded tips at 64 per arm and six drive pieces, that reduced-kernel error is 3.157 Ω.
* **Kernel.** Compare `zero_weak` to `zero_tube` using exactly the same trial and test functions. At 24 per arm the cylindrical kernel increases uniform-mesh error from 1.021 to 1.450 Ω. On the tip-graded mesh it reduces error from 1.844 to 0.081 Ω. The kernel and the ability to represent the ends interact.
* **Basis.** With zero ends and the cylindrical kernel, replacing linear functions with sinusoidal ones reduces the uniform 24-arm error from 2.585 to 1.450 Ω. On the graded cuts it goes from 0.305 to 0.081 Ω. Under the reduced kernel on graded cuts the linear functions actually do better here, 1.397 versus 1.844 Ω.

## How far does the graded result extend?

Absolute complex impedance errors in ohms follow. The columns identify passive segments per arm and pieces across the drive. At 24/3 the sinusoidal calculation has 51 unknowns and the linear one 50. At 64/6 the counts are 134 and 133. Comparing these two resolutions changes both the arm and drive sampling.

| MHz | Linear 24/3 | Sinusoidal 24/3 | Linear 64/6 | Sinusoidal 64/6 |
| ---: | ---: | ---: | ---: | ---: |
| 275 | 0.2050 | 0.0710 | 0.02446 | 0.00985 |
| 285 | 0.2312 | 0.0733 | 0.02611 | 0.01013 |
| 299.792458 | 0.3051 | 0.0807 | 0.03455 | 0.01132 |
| 525 | 27.315 | 3.557 | 4.280 | 0.660 |
| 550 | 34.557 | 4.531 | 5.447 | 0.842 |
| 575 | 33.674 | 4.462 | 5.330 | 0.828 |
| 600 | 26.245 | 3.541 | 4.179 | 0.656 |

The maximum sinusoidal impedance error relative to $|Z_{\rm ref}|$ is 0.282% at 24/3 and 0.0523% at 64/6, rounded up. A small percentage can still mean a significant change in reactance. At 550 MHz, 64/6 gives $1633.2314-j38.2675$ Ω against $1633.2187-j39.1091$ Ω. The observed [reference resolution](reference.md#evidence-and-resolution) is about 0.001 Ω at the lower three points and 0.03 Ω at the upper four.

## Constructing the matched space

Starting with [the original trial functions](sinusoidal.py), subtract each function’s value at the open tip times the following shape on the terminal segment of length $\ell$, leaving all other segments unchanged.

$$
q(s) = \frac{1-\cos(k(s-s_{\rm join}))}{1-\cos(k\ell)} .
$$

The correction stays in the local constant, sine and cosine space. It has unit tip value and zero value and slope at the interior join. The `zero` and `zero_center` rows use this correction directly. Both keep every original column. Across all samples, the basis evaluated at the segment centers has full rank with 2-norm condition number below 2.06. Maximum residual tip value is below $5\times 10^{-16}$. The shortest graded segment is 0.0581 radii long.

The original trial functions exhibit interior value jumps up to $6.3\times10^{-10}$ in this normalization. A jump would contribute concentrated charge to a weak cylindrical model. For `conforming` we solve for the two nonconstant coefficients on each segment at fixed center values, imposing zero tips and continuity of value and slope at every join. This gives $2N$ constraints on $2N$ local coefficients per column. The center values remain identical. Join jumps fall below $3.6\times10^{-14}$ and slope jumps below $5.5\times10^{-12}$ per wavelength. In the strong reduced solve the correction moves impedance by less than $4.2\times10^{-9}$ Ω.

The `zero_weak` and `zero_tube` rows share this continuous trial space. We integrate the weak form using [the same separation panels and Green functions](cylinder.py) as the linear control. At fixed axial separation the two local coordinates move together over an overlap interval. Product-to-sum identities give exact averages of $f_i f_j-f_i'f_j'/k^2$ over that interval. For example, the sine-sine entry averages $-\cos(k(s_i+s_j))$. The remaining one-dimensional integral uses the selected kernel. A series for $\sin t/t-1$ avoids cancellation on the shortest segments. The tube field includes the cylindrical ring factor.

## Checks and reproduction

* The reduced strong and weak matrices for the conforming basis differ by less than $3.9\times10^{-12}$ relative in Frobenius norm. The largest resulting impedance discrepancy is under 4.3 µΩ. The reduced system has a condition number as high as 11,222 even though sampling the trial functions at the centers is well conditioned.
* The primary order here is 16. For both initial frequencies we repeated the uniform 24/3 case and both graded cases at order 24. The strong source rule changes from 8 to 12. The largest change across methods is below $2\times10^{-7}$ Ω. For `zero_tube` it is below $10^{-9}$ Ω.
* Filter to `order=16` for one row per comparison. The `move` column distinguishes an isolated cut movement at the end (`tip`) from quadratic grading (`tips`). The `dr_ohm` and `dx_ohm` columns subtract the spectral reference. The `dz_ohm`, `d90_v` and `d45_v` columns are magnitudes of complex differences. The two sampled fields are θ polarized by symmetry. Blank trial diagnostics are inapplicable to the linear controls. The weak-form matrix comparison appears only on `zero_weak` rows.

Regeneration on one CPU thread takes about 30 seconds in the usual NumPy and PyTorch environment. The spectral targets come from the saved CSV.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
.venv/bin/python -m experiments.galerkin.rims > /tmp/rims.csv
.venv/bin/python -m unittest tests.test_galerkin_rims
```
