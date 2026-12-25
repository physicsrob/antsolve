# A whip, a finite roof and two coax routes

A coax cable can carry a signal inside and radiate from current on the
outside of its shield. Bend the cable to the other side of the mount,
keeping both ends fixed. At 435 MHz the two equal-length routes here
differ by **1.61 dB toward +x**. The change comes from the shape of
the exterior conductor. With this matched source and bonded case,
varying just the lossless line length rotates the phase and changes the
input impedance while leaving gain and current magnitudes unchanged.

![A short whip above a roof and the two cable routes, with exterior currents at the same cut](figures/roof-routes.svg)

## The drawing

The roof is a closed, perfectly conducting **280 × 200 × 24 mm** box
centered at the origin in free space. The feed is at x = +45 mm, y = 0.
A capped whip of radius 2 mm rises 160 mm from the top face. A shield
of radius 3 mm runs down from the underside to an open sleeve representing
the source case. The exterior shield is bonded to the roof. The sleeve
flares to a radius of 15 mm in its first 9 mm and is 45 mm long in total.

Measure depth `d` downward from the underside in mm. The first and last
30 mm of the shield stay straight. Between them its center follows
`x = 45 + offset × sin⁴(π(d − 30)/300)`, with y = 0. Offsets of −60
and +60 mm put the middle of the cable at x = −15 and +105 mm.
The route describes the smooth centerline. Polygonal meshes with an odd
number of bend intervals fall just short of its peak displacement.

The source is 1 V peak behind 50 Ω, so 2.5 mW is available. The line
is lossless, 50 Ω, with relative permittivity 2.1. For its phase delay
use the smooth path between the centers of the two 6 mm drive bands.
That path includes 357 mm of drop plus the extra bend length, the 24 mm
roof thickness and 3 mm above the roof. It is 417.414 mm for either
60 mm detour.

## Run the comparison

Run [the example](../examples/roof_coax.py) from the source directory
with a C++17 compiler on Linux or macOS. Omit `--refine` for a quick
first run. Add `--pattern` for horizontal cuts every 15°.

```sh
python examples/roof_coax.py --refine
python examples/roof_coax.py --refine --detour-mm 40
```

**Input impedance** is at the source end of the line and excludes the
50 Ω source resistor. **Shield current** is the net flow on the exterior
through a ring 30 mm below the underside, positive toward the case.
The table gives its peak magnitude. The interior return current travels
on the other side of the shield. **Realized gain** uses available power
and both polarizations on the horizon. The digits shown are for
reproducing the calculation. See the [mesh comparison](#checks-and-limits)
for the changes with resolution.

| Offset | Exterior choke | Input, Ω | Shield, mA | Gain at +x, dBi |
| ---: | ---: | ---: | ---: | ---: |
| −60 mm | None | 58.95 − j34.40 | 1.825 | **−0.930** |
| +60 mm | None | 64.03 − j31.41 | 2.568 | −2.539 |
| −60 mm | 500 + j200 Ω | 59.47 − j37.77 | 0.213 | **+0.092** |
| +60 mm | 500 + j200 Ω | 61.42 − j38.22 | 0.332 | −0.491 |

The specified choke reduces current at the cut on both routes. The gain
difference falls to 0.58 dB. The same route need not win in every
direction. With the choke, the +60 mm route leads by 0.22 dB toward −x.

### Where along the cable?

![Current falls at the first cut but increases near a minimum farther down](figures/shield-current.svg)

On the −60 mm route the choke reduces the largest sampled current
from 2.80 to 1.24 mA. Both peaks occur about 294 mm down. **At 130 mm
the current goes up**, from 0.10 to 0.31 mA. The choke changes the
current distribution along the cable. A single reading can overstate
the reduction or even give the wrong sign for another location.

To get the profile, call `solve_route(-1, **REFINED)` from
`examples.roof_coax`. For each load, pass the exterior solution’s
`currents[0]` to `roof.shield.measure`. The ring centers in
`roof.shield.centers` include both ends of the exterior shield.

### A second bend size

The positive bend runs nearer the +x edge of the roof. Reducing the bow
to 40 mm tests whether the same route still leads toward +x.

| Offset | Current without → with choke | Gain at +x without → with choke |
| ---: | ---: | ---: |
| −40 mm | 1.253 → 0.197 mA | **−1.070 → −0.100 dBi** |
| +40 mm | 1.575 → 0.268 mA | −1.957 → −0.530 dBi |

The unchoked gain difference was 0.89 dB. Both currents fell by over
80% at the specified cut. Induced current can still flow elsewhere on
the cable.

## How the line and the metal interact

The [exterior mesh](../antsolve/solvers/joint/roof.py) includes the
whip, roof, outside of the shield and case. Three short bands on
continuous metal carry impressed electric fields. The surface solve
gives a complex admittance matrix `Y`. Driving any one band can induce
current at all three. The [circuit](../antsolve/solvers/joint/coax.py)
finds the band voltages consistent with the line and terminations.
A final solve with those voltages gives the actual currents and fields.

```python
from math import sqrt
from antsolve import DefaultSolver
from antsolve.solvers.joint import coax, coax_roof
from antsolve.solvers.joint.types import K_PER_HZ

f = 435e6
roof = coax_roof(route=1, detour=0.060, choke=True)
metal = DefaultSolver().prepare_surfaces(roof.ports, frequency_hz=f, order=8)
y = metal.admittance_matrix()
phase = f * K_PER_HZ * sqrt(2.1) * roof.tem_length
drive = coax.solve(y, zc=50, theta=phase, vs=1, zs=50, bond_ohm=0, choke_ohm=500+200j)
state = metal.solve(voltage=drive.voltage)
ring = roof.shield.index_at_z(roof.shield.centers[0, 2] - 0.030)
current = roof.shield.measure(state.currents[0])[ring]
print(drive.input_impedance.item(), 1000 * current.item())  # Ω and peak mA
```

The short example uses the default mesh. Expect about 60.04 − j37.51 Ω
and −0.181 + j0.271 mA. Set `choke_ohm=0` for the same
drawing without impedance in the choke band. Reuse `y` at the same
frequency and geometry for other loads. Rebuild the electromagnetic
model when moving the cable or changing the frequency. For a sweep, call
`examples.roof_coax.compare(frequency_hz=f, chokes_ohm=(0, z))` with
the choke impedance `z` at each frequency `f` in hertz. The two loads
share a field calculation for each cable route.

### Reference planes and signs

All phasors use $e^{+j\omega t}$, with port currents entering the exterior
model, $I=YV$. The lossless transverse electromagnetic (TEM) line maps
the whip voltage and current to line input voltage $U$ and current $I_s$
toward the mount.

| Band | Positive voltage | Circuit condition |
| --- | --- | --- |
| 1, first 6 mm of whip | Whip relative to roof | Load of the TEM line |
| 2, final 6 mm of shield | Case relative to shield | $V_2=-Z_b(I_2+I_s)$ |
| 3, 12 to 18 mm down | Toward the case | $V_3=-Z_{\rm choke} I_3$ |

The generator obeys $V_s=U-V_2+Z_s I_s$. Here the source case is
bonded to the shield, so $V_2=0$. The circuit also accepts a passive
bond impedance or `bond_ohm=None` for an open bond. Those options have
circuit checks. The route comparison uses the short.

## Checks and limits

**Changing the mesh.** The tables use 4,840 current unknowns and at
least four axial cells across each port. The final mesh has 7,072
unknowns. For the ±60 mm pair, unchoked current moves from 1.825 and
2.568 mA to 1.843 and 2.590 mA. The gain difference moves from 1.610
to 1.617 dB. With the choke, the currents move from 0.213 and 0.332
to 0.215 and 0.333 mA. The gain difference stays within 0.001 dB of
0.583 dB, and the advantage toward −x stays within 0.004 dB of 0.22 dB.
The four input impedances move by less than 0.20 Ω each. For ±40 mm
the unchoked gain difference moves from 0.887 to 0.889 dB.

To repeat the finer check, call `examples.roof_coax.compare` with
`around=16, divisions=8, rings=4, vertical=3, whip_axial=32,
shield_axial=64, case_axial=12, port_panels=4, order=10` and
`limit_bytes=6 * 2**30`. This raises the per-solve memory guard.
The default and `--refine` examples stay within the 4 GiB guard.

Two extra checks put rings at exactly 130 mm on the −60 mm route.
Using 24 sides in place of 16 on the 4,840-unknown drawing gave
0.104 → 0.311 mA. Setting `shield_axial=72` on the finer drawing
gave 0.106 → 0.310 mA.

**Independent calculation.** The checkout includes
`tests/reference/coax_roof.py`. Export the signed bend in mm using
Antsolve. Run the second command in an environment with Bempp-cl 0.4.2.
It can run without Antsolve or PyTorch.

```sh
python -m tests.reference.coax_roof roof.npz --export-mm 60
python tests/reference/coax_roof.py roof.npz
```

The two calculations share the triangles, impressed fields and line
length. Bempp assembles its own [boundary operator](https://bempp-cl.readthedocs.io/en/latest/docs/bempp_cl/api/operators/boundary/maxwell/)
and [far fields](https://bempp-cl.readthedocs.io/en/latest/docs/bempp_cl/api/operators/far_field/maxwell/index.html).
The reference inserts the choke directly into the field equation and
transforms the reflection coefficient along the line. It integrates
shield current across the cut independently.

On the 1,256-unknown mesh across ±40 and ±60 mm, with both loads,
differences were below 0.009 Ω in complex input impedance, 0.009%
in the 30 mm current phasor and 0.004% in the combined vector field
norm over +x, −x, +y and ±z. The comparison uses Bempp regular and
singular orders 8 and 10. At orders 6 and 8 the largest impedance
difference was 0.081 Ω. On two independently drawn meshes for ±60 mm,
the two programs agreed within 0.034 Ω using those lower orders.

**Physical scope.** This is a numerical benchmark for a bonded,
perfectly conducting fixture. It omits the rest of a vehicle, ground,
connectors, shield leakage, cable loss and the physical choke. A
specified impedance represents the choke at one frequency. A different
frequency or position can move a current minimum past the probe. For a
centered rod on a disk, the [aperture solver](coaxial-feed.md) resolves
the coax opening and fringing fields. Its [measurement comparisons](accuracy.md)
do not validate routed shield current on a vehicle.
