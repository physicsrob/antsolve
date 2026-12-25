# Voltage sources and impedance reports

An `EX 0` voltage drives an ordinary segment. An [`EX 5` drive](#charge-discontinuity-source)
places a charge discontinuity at the first end of a segment. For either,
F1 and F2 give the real and imaginary voltage in volts. F4–F6 appear only
in the echo. The [plane-wave forms of EX](incident-reports.md) use those
fields differently.

I2 selects a wire tag and I3 counts segments within that tag starting
at one. Use tag zero for absolute segment numbering. If the voltage
magnitude is below 10⁻²⁰ V, the source defaults to 1 + j0 V.

| Supported I4 | Voltage-source behavior |
| --- | --- |
| 0 | F3 is unused. |
| 1 | A frequency sweep prints an impedance summary. Positive F3 gives the reference in ohms. A blank, zero or negative F3 selects the largest impedance magnitude in the sweep. A single frequency produces no summary. |
| 10 | `EX 0` requests the network admittance diagnostic. F3 is unused. |

## When does the impedance summary appear?

Set I4 to 1 and request a [frequency sweep](cards.md#frequency-sweeps).
Use one wire feed, at most 40 frequencies and no patches, networks
or `CP` request.
At one frequency NEC-2 prints the ordinary input impedance and omits
`INPUT IMPEDANCE DATA`. Repeating `RP` at that frequency still gives
one frequency. A completed two-frequency sweep prints two rows.

For example, [on a seven-segment wire](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/tests/test_impedance_reports.py)
the 250 MHz entry is 50.4108 − j116.965 Ω with the option off, automatic
normalization or a 75 Ω reference. Requesting 250 and 251 MHz adds
the summary. The normalization affects the reported ratio, leaving the
impedance unchanged.

## Charge-discontinuity source

Antsolve accepts one `EX 5` on an **interior segment** of a single,
straight, uniformly segmented `GW` wire in free space. Use the ordinary
thin-wire kernel. Only `LD 5` conductivity loading is optional. Omit
patches, networks, coupling requests and saved structures.

In compatibility mode the [source kernel](../antsolve/kernels/discontinuity.py)
temporarily disconnects the first end and forms a current on the fed
segment and its next neighbor. Its negative field drives the ordinary
factorization, including any conductivity term. NEC-2 adds this current
back to the solved expansion. It evaluates the starred input port at
the **first endpoint**. With segment length $L$ in wavelengths and
coefficients in amperes, that current is $A-B\sin(\pi L)+C\cos(\pi L)$.
The ordinary current table gives $A+C$ at the center. Use the endpoint
current for impedance and accepted power. The [derivation](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/docs/discontinuity.md) follows both Fortran builds.

In [manual job 2](../tests/fixtures/printed/guide01-04.nec), the
0.5 m wire has eight segments. The drive starts at segment 5. The
[compatibility checks](../tests/test_discontinuity_kernel.py) give
the following values.

| MHz | Conductivity in S/m | Input impedance in Ω |
| ---: | ---: | ---: |
| 200 | Perfect conductor | 26.57617 − j632.06043 |
| 250 | Perfect conductor | 47.14309 − j272.37195 |
| 300 | Perfect conductor | 80.55105 + j45.71443 |
| 300 | 3.72 × 10⁷ | 112.42970 + j65.42758 |

```sh
python -m unittest tests.test_excitation_fields tests.test_listing_controls \
    tests.test_discontinuity_kernel tests.test_solver_discontinuity
```
