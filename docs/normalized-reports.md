# Gain and power in NEC-2 reports

The gains printed for each direction and the gain chosen for normalization
are separate choices. In [guide 5](../tests/fixtures/public/guide05.nec),
option `1110` prints vertical and horizontal directive gains but normalizes
the major-axis gain.

The fourth RP integer contains four decimal digits (`XNDA`). A nonzero thousands digit selects vertical and horizontal components, a nonzero tens digit selects directive gain and any nonzero units digit requests averaging on a two-dimensional grid. Only a units digit of 2 suppresses the individual sample rows. Thus `1003` and `1001` give the same tables and distinct input echoes. The hundreds digit selects the normalized component.

| Digit | Component |
| ---: | --- |
| 1 | Major axis |
| 2 | Minor axis |
| 3 | Vertical |
| 4 | Horizontal |
| 5 | Total |

The `normalization` table records the component number and factor in dB. A nonzero sixth real field with magnitude above 10⁻²⁰ specifies the factor. Otherwise RDPAT uses the peak of the selected component. The `normalized` table contains θ and φ in degrees followed by gain in dB. Each sample occupies 29 columns and each number uses F9.2 precision.

NEC prints three columns of samples, filling each from top to bottom. The final line can be 29, 64 or 99 characters wide. For guide 5, the column lengths are 13, 12 and 12. Each frequency needs a complete grid. Antsolve rejects normalized patterns that would clip samples at the horizon or exceed the [storage limit](backend.md#current-scope).

## Signed power

NETWK adds each voltage port’s signed contribution, ½ Re(V I*), to the input power. MAIN subtracts network and structure losses to get radiated power, then prints 100 times the ratio of radiated to input power as efficiency. Equal negative powers therefore print 100% efficiency.

RDPAT scales power gain by the reciprocal of input power and directive gain by the reciprocal of radiated power. It averages linear **power** gain even on a directive grid. DB10 prints −999.99 dB for every linear gain below 10⁻²⁰, including negative values. The complex fields remain available. The backend rejects zero and nonfinite input power for voltage sources and zero and nonfinite radiated power for directive gain.

On a passive antenna above soil, integrate both polarizations over
the upper hemisphere. The outward power must be between zero and the
accepted input power less passive losses. Use
[`diagnostics.pattern_power(result)`](diagnostics.md#integrate-a-deck-pattern)
for a complete pattern, or [`air_power`](design.md#check-the-numerical-result-separately)
for a Python design. Active circuits change the budget.

For example, [two unloaded wires](../tests/test_signed_power.py) 3 mm
apart with `EK` and opposing 1 V sources at 80 MHz give these NEC-2 results.

| Segments | Input power | Listed radiated power | Efficiency |
| --- | ---: | ---: | ---: |
| 7 and 9 | −3.9961 × 10⁻⁸ W | −3.9961 × 10⁻⁸ W | 100.00% |
| 7 and 7 | 1.9043 × 10⁻¹⁰ W | 1.9043 × 10⁻¹⁰ W | 100.00% |

Changing the mesh reverses the sign of input power. A passive pair cannot
supply power to the sources. Investigate the discretization before
interpreting either gain.

## Verification

The [historical reader](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/normalized_reports.py) checked the
complete pattern, labels, averaging and normalization. Of 18 generic
comparisons at `0b7ee13`, 16 passed. Both misses came from the same
minor-axis example below.

```sh
python -m unittest tests.test_report_options tests.test_listing_controls tests.test_signed_power
```

## Limitations

This case sits outside the development score. Both builds and the candidate printed a **−186.49 dB** normalization factor. Both listed the field as linearly polarized with an axial ratio of 0.00000 at each angle. The very weak minor component is sensitive to roundoff.

| θ at φ = 25° | Native minor gain | Candidate minor gain | Native normalized | Candidate normalized |
| ---: | ---: | ---: | ---: | ---: |
| 15° | −186.49 dB | −186.49 dB | 0.00 dB | 0.00 dB |
| 27.5° | −189.50 dB | −999.99 dB | −3.01 dB | −813.50 dB |

At the second point, the candidate uses the legacy gain floor. RDPAT subtracts the factor even from that floor code, which makes the discrepancy visible in the normalized table. The 0.02 dB tolerance still applies to every normalized value.

```text
CE Normalized RP
GW  1    7  -0.42000  -0.07000   0.30000   0.21000   0.27000   1.24000   0.002
GE
FR  0    1    0    0 149.90000  10.
EX  0    1    4    0   1.
RP  0    2    1  200  15.00000  25.00000  12.50000  37.50000   0.00000   0.
EN
```
