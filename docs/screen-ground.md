# Guide 10 with an explicit radial screen

**The direct solve reproduces the electrical results of guide 10.** This Phase 2 control isolates the electromagnetic calculation. Phase 3 also runs the original [two-job deck](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/lineage/printed/guide10.nec), including the rotational copies, [saved factors and extension](ngf.md).

In the first job, `GR` repeats a 30 m radial six times and `WG` saves the
screen. The second job uses `GF` to recover it and attaches a 7.5 m vertical
wire. The [diagnostic](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/tests/test_screen_ground.py) instead supplies seven
explicit `GW` cards in a single free-field job. It uses the rounded REFLC
rotation step of 6.283185308 / 6 radians on each preceding endpoint. The 72
radial segments and six vertical segments have a radius of 3 mm. All seven
wires meet 1 cm above the soil. This is an elevated junction, with no contact
to the ground plane.

Both archived builds use 10 MHz, relative permittivity 4 and conductivity
0.001 S/m. The direct solve generates its own GN 2 Sommerfeld table. A 1 V
source drives segment 73. The two azimuth cuts at 0° and 90° each have 19
samples in 5° steps from the zenith to the horizon.

## Results

The 1981 and NEC2DX reference listings give the same values at printed
precision. All 78 segment identities, connection codes and printed current
rows agree. The direct input impedance is 93.273868 + j18.995401 Ω. Both
historical reports print 93.2739 + j18.9954 Ω.

| Observable | Direct result compared with each archived report |
| --- | ---: |
| Absolute complex impedance difference | 0.0000320 Ω |
| Largest difference in reconstructed complex rEθ | 2.63 × 10⁻⁵ V |
| Largest difference in reconstructed complex rEφ | 3.70 × 10⁻¹² V |
| Largest resolved gain difference | 0.00486 dB |
| Average power gain over 0.5π sr | 0.24024525 versus 0.240245 |

The test compares unrounded direct values with independently decoded native
columns using the [engineering limits](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/criteria.md).
All 76 complex field components pass, including both polarizations at every
null. The largest error used 25% of its local allowance. Vertical and total
gains resolve at 34 directions. The remaining four directions are the zenith
and horizon on both cuts. All horizontal gains are below the 60 dB threshold.

The two calculations use different matrix factorizations. In a comparison
of the printed pattern rows, 89 numeric fields differ in each profile, all
in unresolved components. Their largest complex field difference is
3.70 × 10⁻¹² V against a table floor of 3.72 × 10⁻⁷ V. A phase or dB change
at such a small field has little physical significance. No phase shift or
amplitude correction was applied.

## Local checks

```sh
python -m unittest tests.test_solver_ground_screen tests.test_terrain
```

The historical comparison does not exercise [saved-file semantics](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/ngf/README.md),
state transfer across `NX`, historical disk partitioning or full report layout.
It isolates the electrical agreement of this particular geometry. It supplies
no evidence of physical accuracy beyond historical NEC-2 agreement.
