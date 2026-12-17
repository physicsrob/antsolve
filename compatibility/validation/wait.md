# Audit of the horizontal-loop comparison

**The primary inductance expressions agree when the elliptic integral conventions are aligned.** Burke, *NEC-5 Validation Manual*, §4.2, printed pp. 44–45, PDF pp. 46–47, compares Eqs. (4) and (5) with the integral in Eq. (2). The text reports different results. The [independent numerical check](wait_check.py) recovers the same value from all three.

## Why the convention matters

In [Wait and Spies, 1973, Eq. (6) and the definitions immediately after it](https://stacks.cdc.gov/view/cdc/8861/cdc_8861_DS1.pdf#page=104), K and E take the modulus k. A squared k appears inside the integrand. [SciPy K](https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.ellipk.html) and [E](https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.ellipe.html) take the parameter m = k². Use that convention for the functions below.

Write b = wire radius / loop radius, q = −4/b², D = √(4 + b²), k = 2/D and m = k². In parameter notation the two expressions for P are

```text
(4)   2/k [(1 − m/2) K(m) − E(m)]
(5)   (2 + b²)/b K(q) − b E(q).
```

For the complete integrals the [NIST imaginary-modulus transformation, 19.7.5–6](https://dlmf.nist.gov/19.7#E5) gives K(q) = (b/D)K(m) and E(q) = (D/b)E(m). Substitution reduces both expressions to (2 + b²)K(m)/D − D E(m). Near m = 1 the code computes 1 − m as b²/(4 + b²) to avoid cancellation.

## Numerical cross-check

Use the stated ka = 0.05, wire radius 10⁻⁶λ and relative permittivity 16 − j160. Here ka uses the free-space wave number, independent of the elliptic modulus above. The low-frequency secondary term uses the conductivity, giving 2A² = 160(ka)². We used positive-time phasors and c = 299.8 × 10⁶ m/s. The reference calculation adds the manual's leading free-space radiation resistance. It assumes a uniform current and a quasistatic conducting half-space.

| Primary term P | Value |
| --- | ---: |
| Direct Bessel quadrature, Eq. (2) | 9.06134279145 |
| Wait–Spies, Eq. (4), converted | 9.06134279145 |
| Negative parameter, Eq. (5) | 9.06134279145 |
| Deliberate control passing k as m to K and E | 9.40791641633 |

For the direct calculation split the positive real axis into panels of width min(π, 4/B), with B the decay coefficient for each integral, ending beyond Bx = 40. Compare orders 12 and 20 for the primary, 32 and 48 for the secondary. The largest observed dimensionless difference across the checks was below 2 × 10⁻¹³. This is a numerical consistency check, with no bound on physical modeling error.

| Height/λ | X with consistent definitions | X with wrong-parameter control |
| --- | ---: | ---: |
| 1 | 170.69 Ω | 177.22 Ω |
| 10⁻⁵ | 170.21 Ω | 176.74 Ω |

The deliberately mismatched convention reproduces the manual's 177.2 and 176.7 Ω figures to their printed precision. The author's computation is unavailable, so the original cause remains unconfirmed. The convention affects a height-independent term. It cannot explain a different slope versus height in a full-wave solver. Preserve the [six reference points](evidence/wait.json) for future comparator checks only.

Run `python -B -m compatibility.validation.wait_check` in the study SciPy environment. The numerical replay test is `tests.test_physics_validation_science`. No values enter a solver or conformance threshold.
