# Voltage sources and impedance reports

Use `EX 0` to drive a wire segment. For a center feed, divide the wire
into an odd number of segments and select the middle one. On a wire with
tag 1 and 21 segments, `EX 0 1 11 0 1` applies 1 V to segment 11.
An [`EX 5` drive](#charge-discontinuity-source) places a charge
discontinuity at the first end of the selected segment.

I2 selects a wire tag and I3 counts segments within that tag starting
at one. Use tag zero for absolute segment numbering. F1 and F2 give the
real and imaginary parts of the peak voltage in volts. A magnitude
below 10⁻²⁰ V defaults to 1 + j0 V. F4–F6 appear only in the echo.
[Plane waves](incident-reports.md) use these fields differently.

| I4 | Voltage-source behavior |
| --- | --- |
| 0 | Report the ordinary input impedance. F3 is unused. |
| 1 | Request an impedance summary. Positive F3 specifies the reference in ohms. A blank, zero or negative F3 selects the largest impedance magnitude in the sweep. |
| 10 | `EX 0` requests the [network admittance diagnostic](networks.md#driving-point-admittance-asymmetry). F3 is unused. |

Use `result.solution.ports[0].current` for the first source's current
in amperes. The ratio of source voltage to this current gives its
impedance. A segment-center sample can differ from the port current.

## When does the impedance summary appear?

Set I4 to 1 and request a [frequency sweep](cards.md#frequency-sweeps).
Use one wire feed, at most 40 frequencies and no patches, networks
or `CP` request. These limits apply whenever I4 is 1.

A single frequency gives the ordinary input impedance alone, even
with several `RP` requests. A sweep of two or more frequencies adds
`INPUT IMPEDANCE DATA`. The last result of the sweep carries
`impedance_sweep`. Its `normalized` values are the complex impedances
divided by `reference_ohm`. Changing the reference leaves the original
impedances unchanged.

## Charge-discontinuity source

Antsolve accepts one `EX 5` on an **interior segment** of a single,
straight, uniformly segmented `GW` wire in free space. Use the ordinary
thin-wire kernel. For a lossy wire use [`LD 5` conductivity loading](cards.md#loads).
Omit all other loads, patches, networks, coupling requests and saved
structures.

This example adapts job 2 on page 97 of Burke and Poggio's
[NEC-2 User's Guide](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=105)
(January 1981). Segment 5 starts at the center of the eight-segment
wire. The first `XQ` sweeps frequency with a 50 Ω reference. The
`LD 5` card then adds conductor loss for a second solve at 300 MHz.

```python
from antsolve.compat import simulate

run = simulate("""CE Charge discontinuity on a 0.5 m wire of radius 10 micrometres
GW 0 8 0 0 -.25 0 0 .25 .00001
GE
FR 0 3 0 0 200 50
EX 5 0 5 1 1 0 50
XQ
LD 5 0 0 0 3.72e7
FR 0 1 0 0 300
EX 5 0 5 0 1
XQ
EN
""")
sweep = run.results[2].impedance_sweep
print(sweep.frequencies_mhz, sweep.normalized)
for result in run.results:
    print(result.frequency_mhz, result.impedances[0])
```

| MHz | Conductivity in S/m | Compatibility mode input impedance in Ω |
| ---: | ---: | ---: |
| 200 | Perfect conductor | 26.57617 − j632.06043 |
| 250 | Perfect conductor | 47.14309 − j272.37195 |
| 300 | Perfect conductor | 80.55105 + j45.71443 |
| 300 | 3.72 × 10⁷ | 112.42970 + j65.42758 |

In compatibility mode the [source kernel](../antsolve/kernels/discontinuity.py)
evaluates the starred port at the **first endpoint**. With segment
length $L$ in wavelengths and coefficients in amperes, the port current
is $A-B\sin(\pi L)+C\cos(\pi L)$. The ordinary current table gives $A+C$
at the center. Use the endpoint current for impedance and accepted power.
