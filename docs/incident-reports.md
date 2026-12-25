# Plane waves and receiving patterns

Use `EX 1`, `EX 2` or `EX 3` to illuminate an antenna without a voltage
source. Look for induced currents, scattered fields or a receiving
pattern. There is no feed impedance.

## Plane-wave excitation

The direction on `EX` points **toward the source**. Measure θ from +z
and φ from +x toward +y. A wave arriving from directly overhead has
θ = 0° and travels downward. The direction on `RP` points **toward the
observer**.

* I2 and I3 give the counts in θ and φ. Zero means one except for `PT 2`.
  Set I4 to zero.
* F1–F3 give the initial θ, φ and polarization angle η in degrees.
  F4 and F5 give the θ and φ steps in degrees. F6 is the axial ratio.

| EX kind | Polarization | Quadrature coefficient a |
| --- | --- | --- |
| 1 | Linear | 0 |
| 2 | Right-handed | −j F6 |
| 3 | Left-handed | +j F6 |

**Set F6 to zero for `EX 1`.** All three kinds divide the reported
scattering power ratio by 1 + F6². For a linear wave, changing F6
from 0 to 1 leaves the fields and currents unchanged but halves the
ratio, reducing levels above the reporting floor by 3.01 dB.

## What a solution contains

This dipole receives waves from four directions at each of two
frequencies. For every arrival, `RP` samples the scattered field
at θ = 30°, φ = 0°.

```python
from antsolve import simulate

run = simulate("""CE Vertical dipole
GW 1 7 0 0 -.2 0 0 .2 .001
GE
FR 0 2 0 0 200 10
EX 3 2 2 0 10 30 20 5 10 .5
RP 0 1 1 0 30
EN
""")
for result in run.results:
    wave = result.execution.incident
    current = result.solution.currents[3]  # segment 4, amperes
    level = result.observations[0].pattern.total_db[0]
    print(result.frequency_mhz, wave.theta, wave.phi, current, level)
```

Expect eight rows. At 200 MHz the arrival directions (θ, φ) are
(10°, 30°), (15°, 30°), (10°, 40°) and (15°, 40°), then the sequence
repeats at 210 MHz. The first scattering level is about **−52.21 dB**.
Within each `RP` grid, observation θ also varies fastest.

Use a single arrival direction for [near fields](backend.md#field-requests)
with `NE` or `NH`. Omit networks, `RP 1` and directive or normalized
`RP` options for plane waves.

## Receiving summaries

Use `PT 2` to compare the current at one wire segment across arrivals.
Here `PT 2 1 4` selects segment 4 of tag 1. Use a single frequency,
positive θ and φ counts giving at most 200 waves, and a plain `XQ`.
Leave out patches, charge and field requests.

```python
from antsolve import simulate

run = simulate("""CE Receiving pattern at the dipole center
GW 1 7 0 0 -.2 0 0 .2 .001
GE
FR 0 1 0 0 200
EX 1 3 1 0 30 0 0 30 0 0
PT 2 1 4
XQ
EN
""")
pattern = run.results[-1].receiving
print(pattern.segment, pattern.reference_a)
for wave, ratio in zip(pattern.waves, pattern.normalized):
    print(wave.theta, ratio)
```

Only the final result carries the summary. `pattern.currents` holds
complex center currents in amperes. `pattern.normalized` divides their
magnitudes by the peak, about **0.476 mA** at θ = 90°. The listing also
gives levels in dB.

## Polarization convention

Let **w** point along propagation, **p** = cos(η) **e**θ + sin(η) **e**φ
and **q** = **w** × **p**. The electric polarization is **p** + a **q**
and the magnetic polarization is **q** − a **p**.

The default solver integrates the wire excitation along the test
functions. [Compatibility mode](../antsolve/kernels/incident.py)
samples the negative tangential electric field at each wire center.
Both use magnetic field equations on [patches](surfaces.md).

Over ground the reflected wave reverses its vertical propagation
component. Perfect ground gives −1 for both reflection coefficients.
`GN 0` and `GN 2` use the same incident-wave reflection coefficients.
The [Sommerfeld table](somnec.md) affects the interaction matrix
separately.
