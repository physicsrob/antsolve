# Reading normalized NEC-2 gain reports

The [independent reader](../compatibility/normalized_reports.py) checks a complete ordinary RP grid and its optional average, normalization factor and normalized gains. It checks the power or directive label and the displayed polarization components separately from the chosen normalization component. In [guide 5](../compatibility/models/free/guide05.nec), option 1110 prints vertical and horizontal directive gains but normalizes the major-axis gain.

The fourth RP integer contains four decimal digits (`XNDA`). A nonzero thousands digit selects vertical and horizontal components, a nonzero tens digit selects directive gain and any nonzero units digit requests averaging on a two-dimensional grid. Only a units digit of 2 suppresses the individual sample rows. Thus `1003` and `1001` give the same tables and distinct input echoes. The hundreds digit selects the normalized component.

| Digit | Component |
| ---: | --- |
| 1 | Major axis |
| 2 | Minor axis |
| 3 | Vertical |
| 4 | Horizontal |
| 5 | Total |

The `normalization` table records the component number and factor in dB. A nonzero sixth real field with magnitude above 10⁻²⁰ specifies the factor. Otherwise RDPAT uses the peak of the selected component. The `normalized` table contains θ and φ in degrees followed by gain in dB. Each sample occupies 29 columns and each number uses F9.2 precision.

NEC prints three columns of samples, filling each from top to bottom. The final line can be 29, 64 or 99 characters wide. For guide 5, the column lengths are 13, 12 and 12. The reader restores the RP order, checks each angle against the control echo and requires a complete grid at every frequency. Horizon clipping and storage truncation leave incomplete grids and produce a diagnostic.

## Verification

Both MAIN routines turn the thousands and tens digits into switches. RDPAT tests for 0 and 2 at label 23. The [report controls](../tests/test_report_options.py) exercise these branches, the single-cut override, job boundaries and nonempty terminators on a seven-segment dipole. All 30 native comparisons passed. The report reader also rejects missing samples, a missing average or the wrong component labels even if the two reports have the same defect.

Run `python -m unittest tests.test_normalized_reports`. Set `ANTSOLVE_STUDY` to the recovered study directory to include the native guide 5 checks. The two primary builds give 9.75 dB for the crossed-line LPDA and the January 1981 uncrossed control gives 9.63 dB. All three tables contain 37 observations from θ = 90° through −90°.

Nine generic controls ran in each of the January 1981 and NEC2DX builds. They exercised all five components, directive gain, an average before normalization, a manually specified factor and a frequency sweep. The independent reader decoded all 18 listings. With the [existing comparison criteria](../compatibility/acceptance/criteria.md#directive-and-normalized-power-patterns), 16 of 18 comparisons passed at commit `0b7ee13`.

## Limitations

The two failed comparisons come from one unresolved minor-axis case, reproduced below. It stays outside the development denominator. Both builds and the candidate printed a **−186.49 dB** normalization factor. Both listed the field as linearly polarized with an axial ratio of 0.00000 at each angle. The very weak minor component is sensitive to roundoff.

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
