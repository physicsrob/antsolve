# Development comparison rules, revision 1

These provisional limits were specified before evaluating the new package. They test ordinary NEC-2 wire reports using historical Fortran as the reference. They do not establish release tolerances or physical accuracy. Revisit a rule only for a documented reason independent of the score. Keep the original measurements and report changes in policy separately.

## Behavior

Require matching decoded control echoes (including sources, loads and card order), near-request replacements, job, trigger, frequency, section sequence, row order, dimensions, segment and port identities, connections, feed voltages and observation coordinates. Compare network declarations, line type and endpoint order. Allow one printed increment for a resolved TL length. Match the requested range, its magnitude factor and the solid angle as printed.

Compare segmentation centers, lengths, radii and orientation to one increment (0.00001 m or degree). Allow 0.0001 wavelength in current/charge centers and 0.00001 wavelength in segment lengths. This permits adjacent rounding at a display boundary. A different endpoint connection always fails. A behavior mismatch prevents a numerical pass. This layer checks evidence visible in the listing. It cannot prove every internal state transition, unprinted input digit or external file effect.

## Numerical results

Apply the following checks **to every aligned row**. A passing norm over an entire table could hide a bad feed or observation. Use complex differences in physical units. Compare both rectangular and polar current or charge representations, reconstruct phasors directly and keep the printed propagation phase. Never fit a phase offset. For a reference quantity of magnitude `r`, use the largest of the absolute floor, any specified table floor and `r × (engineering limit + display allowance)`.

| Observable | Relative engineering limit | Display allowance | Absolute floor |
| --- | ---: | ---: | ---: |
| Feed or terminal impedance | 0.0001 | 0.00001 | 0.001 Ω |
| Current, admittance or terminal voltage at a port | 0.0001 | 0.00001 | 1 nA, 1 nS or 1 nV |
| Port power | 0.0001 | 0.00001 | 1 nW |
| Segment current or charge density | 0.00001 | 0.0001, plus 0.001° for polar | 1 pA or 1e−21 C/m |
| Near E or H components and peak | 0.0001 | 0.0001, plus 0.01° for components | 1e−12 V/m or 1e−15 A/m |
| Far E components | 0.0001 | 0.00001, plus 0.01° | 1e−12 V/m |
| Each budget term | 0.0001 | 0.0001 | 1 nW |
| Average power gain, complex dielectric constant | 0.0001 | 0.00001 | 1e−9 |
| Wavelength | 0 | 0.0001 | 0 |

For segment currents, charge densities, fields and budget terms, also allow one millionth of the largest reference magnitude in the same table and representation. This limits the influence of cancellation and roundoff near zero. The port checks always apply per source or terminal without a table floor. Display allowances bound the sum of two half increments of a five- or six-significant-digit field. Convert phase increments to radians for the phasor bound. Compare angular errors modulo 360°, or 180° for ellipse tilt.

* Allow 0.02 percentage point in efficiency and 0.02° in range phase.
* Allow 0.02 dB in each resolved gain, including both polarizations. This is 0.01 dB plus one printed increment. Resolve samples within 60 dB of the reference peak total gain **in either listing**, so a spurious lobe cannot hide in a reference null. Exclude the −999.99 floor code from peak detection. Still test both complex fields everywhere and count all changed printed values, including changes at nulls.
* At resolved total gain, require axial ratio within 0.0002 and tilt within 0.02°. Ignore tilt only where the reference ratio is at least 0.999, because a nearly circular ellipse has an ill-defined major axis. Require the same sense except for a change between LINEAR and a handed label when both ratios are at most 0.00002, one increment above the historical linear threshold.

The [earlier feasibility experiments](../../research/numerics.md) motivate the order of magnitude for current, impedance, gain and the null mask. They compared another solver. These additional choices are engineering judgments for development. The impedance floor corresponds to 20 parts per million of a 50 Ω load. The field and power limits probe errors on the scale of the historical integration criterion. A reference of zero has an absolute limit, never a division by zero.

## Printed output

Use the independent [report reader](../reports.py). Require the same ordered sections, headings, labels, units, widths, fixed columns and literal records. Check decimal precision and exponent spelling on the decoded wire data rows. Allow the executable banner, valid elapsed times, LF versus CRLF, and numerical differences within the limits above. Missing disk-storage diagnostics fail layout even if all decoded values agree. Keep untimed hashes and exact changed-cell counts for investigation. Neither exact floating-point equality nor matching a timing value is a gate.


## Representation checks added after the first run

Mutation tests caught two invalid representations that survived the numerical checks. A negative field magnitude with a 180° phase shift gives the same complex number. An invented −800 dB gain can fall below the comparison floor. Reject negative magnitudes, axial ratios outside [0, 1] and gains below −200 dB unless they use the −999.99 code. These additional checks follow the printed DB10 and RDPAT domains. The engineering tolerances above are unchanged.

## Phase 2 extension for surface rows

These rules were set before testing the new mixed operator. The Phase 1 limits
above still apply, including every feed, every resolved pattern sample and both
complex far fields.

Require patch data and current tables in order, with matching row counts and
one-based identifiers. Allow one printed increment in each coordinate of a
patch center (0.00001 m in geometry or 0.001 wavelength in currents), in area
(0.00001 m²) and in every normal and tangent component (0.0001). Check labels,
units, line breaks, field widths and precision, including the separate line
for the current row identifier. Reject a negative tangential magnitude.

Compare surface current density in A/m in both representations. Use the
segment-current engineering limit of 0.00001, a floor of 1e−12 A/m and the
same one-millionth table floor per representation as above. For each of
the two tangential phasors add 0.0001 plus 0.01° in radians to the relative
limit. For each of the three Cartesian phasors add 0.01 for the printed
three-significant-digit components. The higher-precision tangential checks
apply independently, even when the Cartesian values print identically.

The ground-table format is an additional diagnostic. Compare the complex
dielectric and all four components throughout each of the three grids against
the original generator. Confirm each profile's dimensions, component order,
grid coordinates and record structure before using a historical table for
interpolation tests. Model acceptance uses the candidate's own generated table.

## Surface-only and receiving structures

For plane waves require the incident-wave declaration at every solution.
Match the printed theta, phi, polarization angle, handedness or linear type,
axial ratio and incidence order exactly. Do not require or invent an antenna
feed or a transmitter power budget for an incident wave. Check the same
geometry, wire and surface current, near-field and far-field limits as above.
Apply the same dB and null rules to the printed scattering pattern. No
absolute phase rotation, row rescaling or input-power fit is allowed.

## Segment coupling

For an ordinary CP isolation table match both tag-relative addresses and
both resolved absolute segment numbers in order. Compare maximum coupling
in dB to 0.011 dB (0.01 dB plus one printed increment). Apply the same
complex impedance rule as for a voltage port separately to the load and
input impedances. Require the table immediately after the solve completing
the requested set of single-source drives. Extra, missing, reordered or
incomplete pairs prevent a pass. Specialized diagnostic or normalized
tables without independent criteria remain unverified.

## Cylindrical ground-wave fields

Treat RP 1 as its own table. Require the same printed radius, azimuth and
height for each sample in height-first order. Verify the table at every
requested frequency, including observations of retained currents. Test
the three complex electric fields in V/m (theta, phi and radial) at
every point with the near E limits above. The printed magnitudes and
phases have the same precision as near E. Use no fitted phase offset,
gain floor or angular mask. A radiation pattern cannot substitute for
the radiated fields near ground.

## Directive and normalized power patterns

Require the requested power or directive label, choice of polarizations,
normalization component and ordered angles. Preserve the original RP field,
gain, polarization and averaging checks. For a normalized table, require
all points in the prescribed three-column arrangement, exactly one
normalization factor and 0.02 dB agreement on that factor and each
normalized value. Values at the printed floor have the factor subtracted
as in RDPAT. These extra checks are intentionally conservative. Reject
normalization with a truncated grid.

For the optional driving-point admittance diagnostic require both segment
identifiers in the same order and compare the maximum and RMS separately.
Each dimensionless error may differ by 0.002 relative (including the
four-significant-digit print increment) or 1e−10 absolute. Require both
records immediately before the network connection data.

## Discontinuity feeds, receiving currents and impedance sweeps

Require the EX 5 discontinuity marker in the segment field, the correct
source segment and the ordinary feed limits. Check the separate reported
segment-center currents as before. In a multi-frequency impedance summary
match every frequency, the reference segment and normalization mode.
Compare the complex reference, rectangular and polar impedances with
the feed limits. For normalized impedance use a dimensionless floor of
1e−9. The polar phase adds 0.01° in radians to the relative allowance.
Require a positive reference impedance and nonnegative magnitudes.

PT 2 reports receive current for a selected segment at each incident angle.
Match the absolute segment, incidence order, coordinates, polarization and
grid exactly. Check complex currents and the normalization factor with
segment limits, allowing 0.01° in phasors. Compare normalized magnitudes
with 0.00011 relative or 1e−6 absolute, and normalized dB within 0.02 dB
where either normalized magnitude reaches 0.001. Keep the phasor test
at all samples and reject malformed fields or missing normalized tables.

## Saved systems and plot files

For a program with a file request, require the original listing and file effects on the same run. Require the exact set of declared files. Omission, an unexpected effect or an unavailable reference cannot pass. Do not count scratch tapes, host timers or files supplied as inputs as output products. Compare the native serializations of each profile separately.

* For PL plot output and the NEC2DX geometry dump, preserve the request, rows, ordering, field widths, component selection and precision. Check agreement with both the listing and the independent reference. Apply the same physical limits as for the corresponding quantities in the listing, with the resolution of each file taken into account. A degree or dB tolerance does not apply to linearly scaled values. Keep the stricter byte comparison for files without a reviewed reader.
  The [plot file checks](../../docs/plots.md) require resolved gains within 0.01 dB under the 60 dB mask, current within 10⁻⁵ relative, near and far fields within 10⁻⁴ relative, and the ordinary absolute and table floors. Compare coordinates with a relative allowance of 10⁻¹⁰ plus 10⁻¹² absolute and topology exactly. Check consistency with the corresponding printed values separately.
* For WG, check the binary Fortran framing, record lengths, integer representation, real precision, declared dimensions, symmetry, comments and topology. Compare all meaningful geometry fields at 10⁻¹⁰ relative plus 10⁻¹² absolute, with signed zero equivalent. Check loaded impedances and material constants at 10⁻⁹ relative plus 10⁻¹² absolute. Check all embedded Sommerfeld samples with the existing grid limit. Check the complex symmetry transform and the operator reconstructed from every factored block. Use a relative Frobenius limit of 10⁻⁸ per block and a 10⁻¹² absolute floor on the norm, consistent with the earlier [assembly traces](../../docs/numerics.md). Pivot numbering must be valid in the native format. A different valid pivot sequence can represent the same operator. Exclude compiler padding and unused COMMON storage from numeric comparisons.
* For GF, preserve the loaded header, saved segment and patch identities, connection order, added unknown count, frequencies and output tables. Apply the ordinary engineering limits to the complete solve. Cross-read the generated file in the corresponding historical program on controlled inputs. Compare a separate read of an authentic reference file with the original continuation. A direct rebuild of all elements is a separate diagnostic.

The historical file formats are local to the two pinned GNU builds. Direct native reads are restricted to trusted, bounded controls. The independent capture scorer does not execute Fortran.

## Reference completeness for independent qualification

Before comparing candidate values, check the reference against its own control echoes and the deck's ordered control labels. Require ordinary voltage feeds at new solves, the declared source segments, requested current and charge rows, complete budgets, sweep visits, near grids, angular grids in order, ground clipping and requested averages. Preserve the historical exceptions for replaced or pending near requests, repeated triggers, empty grids and suppressed angular rows. Use the separate readers for incidence, cylindrical fields and normalized tables. For comparison of ordinary RP angles with their own six-significant-digit control echo, allow half the display increment plus the propagated echo rounding of start and step. The two printed grids must still agree exactly.

An unavailable native ground grid, failed launch, timeout, interrupted pair, dirty exit or incomplete capture cannot pass. A missing or unexplained external file prevents success even when both sides agree on the report. Retain the original evidence. Never infer a successful comparison from an unsupported or unreadable output. The checks target the observable contract. They cannot establish every unprinted internal decision.
