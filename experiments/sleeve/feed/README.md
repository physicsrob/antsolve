# How much does the driven length matter?

**Halving the driven length changes the input impedance by 1.73 Ω
and the wall shift by 1.723 mΩ.** With a fixed 40 mm drive, changing
only the bridge panels moves those quantities by at most 1.03 mΩ
and 1.06 µΩ respectively.

Use the [insulated site](../site/protocol.md) at 7.1 MHz. The PEC wire,
its continuous jacket, soil and both 5 mm bottom bends stay in place.
Along the straight bridge at z = 1 m, apply 1 V peak towards +y, either
25 V/m over ±20 mm or 50 V/m over ±10 mm. The second field is zero on
the rest of the bridge. Each field also defines its own mean current
for $Z=1/I$. This models a change of the impressed field on continuous
metal. The [proposed bench test](../bench/README.md) still needs to
characterize the transformer and feedline.

The [projected jacket](../../../antsolve/solvers/joint/_jacket.py) retains
polarization charge on both sleeve surfaces and both annular ends.
The leading polarization current moments contribute to radiation and
coupling with the wall and soil. The port and leg readings use the
recovered metal current. Each voltage acts on that same metal current
even where the jacket covers the drive.

## Controls

The two overlapping `Port` arrays share one tube. Each row of
`solve_drives` selects just one imposed field and both rows share
one factorization per wall setting.
Keep m = 1, ground order 10, and the wall centred at y = 301 mm.
The split and graded meshes leave all 94 panels outside the bridge
unchanged. On the graded mesh, divide **each** original 10 mm panel
into 1, 4, 4 and 1 mm so both drives end at fine panels.

| Mesh | Tube panels | Across bridge | Self, mutual orders | Wall divisions |
|---|---:|---:|---:|---:|
| guide | 98 | 4 | 8, 6 | 8 × 1 × 16 |
| split | 102 | 8 | 8, 6 | 8 × 1 × 16 |
| graded | 110 | 16 | 8, 6 | 8 × 1 × 16 |
| wire | 196 | 8 | 10, 7 | 8 × 1 × 16 |
| fine | 196 | 8 | 10, 7 | 10 × 1 × 20 |

A subscript 0 omits the wall and 1 includes it. $W=Z_1-Z_0$.
Measure both leg currents upwards at z = 8 m, nearer leg first. C is
their half sum and D their half difference. J and H are total jacket
and wall heat at the same voltage. Compare the complex differences
before taking magnitudes.

## The 20 mm drive minus the 40 mm drive

On the fine grid, $W$ moves from $-0.243582+0.295059j$ Ω to
$-0.242051+0.294269j$ Ω, a change of about 0.45%.
The fixed span is the largest distance between **40 mm** results on
guide, split and graded. The paired span is the largest distance between
**20 mm minus 40 mm** results across all five meshes.

| Quantity | Fine at 40 mm | Fixed span | Fine change at 20 mm | Paired span |
|---|---:|---:|---:|---:|
| Z₀ | 295.9438 − 696.5894j Ω | 1.03 mΩ | −1.24163 + 1.20135j Ω | 6.37 mΩ |
| Z₁ | 295.7002 − 696.2943j Ω | 1.03 mΩ | −1.24010 + 1.20056j Ω | 6.36 mΩ |
| W | −243.582 + 295.059j mΩ | 1.06 µΩ | +1.532 − 0.790j mΩ | 6.415 µΩ |
| C₁ | −0.44114 + 2.14929j µA | 0.883 pA | −8.27 − 70.14j pA | 0.055 pA |
| D₀ | 0.244859 − 1.356238j mA | 109 pA | +0.217 − 1.210j nA | 0.162 pA |
| D₁ | 0.244859 − 1.356332j mA | 109 pA | +0.217 − 1.211j nA | 0.161 pA |
| J₀ | 637.878 nW | 1.95 pW | +0.604 nW | 17.3 pW |
| J₁ | 638.094 nW | 1.95 pW | +0.604 nW | 17.3 pW |
| H | 11.4812 nW | 0.534 fW | +1.153 pW | 3.18 fW |

**All nine changes resolve under these numerical controls.** The
numerical allowance adds the paired span to the change in the paired
result from inserting a wall surface filled with air. The replay
requires this sum below one third of the smallest computed magnitude
of the width effect. For W the air term is 4.555 µΩ, even though the
spurious shift at 40 mm is 985 µΩ. The total allowance is 10.97 µΩ,
or 0.64% of the smallest width effect on W. The largest relative
allowance is 2.92% for jacket heat.
Matching the meshes matters. Refining the wall alone moves H at 40 mm
by 27 pW, more than the effect of the narrower drive.

Compared with the earlier jacket calculation at `1651b62`, the fine
40 mm wall shift moved by 283 µΩ. Its **width effect** moved by only
1.34 µΩ, below the mesh span alone. The width effect on Z₀ changed by
0.098 mΩ against a 6.37 mΩ span. For D₀ and D₁ the width effect moved
by 2.14 pA, exceeding their 0.162 and 0.165 pA numerical allowances.
This amounts to 0.17% of the 1.23 nA effect. These controls do not
bound model error.

At either width the successive mesh comparisons in the replay pass
the site movement targets. The no-wall common current stays below
1.28 fA. The replay also checks both cross admittances for reciprocity,
the port current against a Simpson integral and power balance including
both soil channels. The largest fractional imbalance is below
$1.6 \times 10^{-12}$. These checks leave angular order, soil quadrature
and the jacket approximation fixed. They give no experimental error bound.

One diagnostic explains much of the change in $W$. From the two
no-wall impedances, compute the change in admittance
$A=1/Z_{0,20}-1/Z_{0,40}$, about $2.13+j3022$ nS. Try adding the
same shunt admittance with the wall present. This predicts

$$
W_{20} \simeq
\frac{W_{40}}{(1+A Z_{0,40})(1+A Z_{1,40})}.
$$

The prediction misses by about 23 µΩ, roughly 1.3% of the width
effect on $W$. This check is specific to this placement and frequency.

## Replay

From the checkout, check the archived observations with Python's
standard library. Each CSV records both 1 V drives. Wall 2 is the fine
wall surface filled with air.

~~~sh
python -S -m experiments.sleeve.feed.check
python -S -m unittest experiments.sleeve.feed.test_check
~~~

To repeat the field solves with the Antsolve dependencies, run one BLAS
thread and use a separate output folder. The optional cache stores
fixed kernel integrations. All source responses and powers are fresh.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python -m experiments.sleeve.feed.study guide split graded wire fine \
    --out .build/feed --cache .build/site-cache
python -S -m experiments.sleeve.feed.check --folder .build/feed
~~~
