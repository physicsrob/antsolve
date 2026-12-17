# Report reader changes after the first assessment

Use the [base rules](criteria.md) with the three interpretations below for subsequent assessments. Preserve the earlier [registration](evidence/phase3/qualification/freeze.md) and its reader at `7a55c3a` for the first assessment. Score the same later captures with both readers when quantifying the effect of these changes. Retain the base rules' limits on fields, gain, impedances, currents and power.

## Radiation pattern before ground is enabled

Both original programs print a radial screen block for `RP 4` in free space. The expected count is exactly zero. Retained dimensions after `GN -1` may be nonzero. The ground parameters, row order and literal formatting must still agree. A zero-wire screen over active ground fails. See the [independent controls](../../docs/terrain.md#a-pattern-requested-before-gn) and [reader](../terrain_reports.py).

## Deferred observations

In a frequency sweep, `NE` and `NH` can wait for an execution trigger. If the entire job ends without triggering a solve, expect geometry, the complete ordered segment table and applicable request replacement warnings. Do not require a fabricated observation. A real trigger still requires a result. Check completeness independently for each job. See the [reader](../reports.py) and [tests](../../tests/test_observation_order.py).

## Network pivot warnings

The historical `PIVOT` record includes a step index and a printed squared magnitude. Require the same count, placement, frequency, order, step, field widths, precision and exponent. Reject nonfinite values, negatives and a squared magnitude of `1e-10` or greater. Allow the magnitude alone one increment at its printed precision. Require an exact decimal comparison to `10^(k−8)` for exponent `k`. Count each changed value even within this allowance. Reject a pivot line elsewhere. See the [controls and mutation tests](../../docs/network-pivots.md#development-reader-extension).

A structurally valid diagnostic does not make a nonfinite answer valid. Unclean runs and missing or unverified results remain failures for every assessment.
