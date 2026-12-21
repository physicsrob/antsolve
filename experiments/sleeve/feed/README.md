# How much does the driven length matter?

**Halving the driven length changes the input impedance by 1.73 Ω
and the wall shift by 1.725 mΩ.** With a fixed 40 mm drive, changing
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

## Controls

Both excitations share one metal and one factorization per wall setting.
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

On the fine grid, $W$ moves from $-0.243758+0.295281j$ Ω to
$-0.242225+0.294490j$ Ω, a change of about 0.45%.
The fixed span is the largest distance between **40 mm** results on
guide, split and graded. The paired span is the largest distance between
**20 mm minus 40 mm** results across all five meshes.

| Quantity | Fine at 40 mm | Fixed span | Fine change at 20 mm | Paired span |
|---|---:|---:|---:|---:|
| Z₀ | 295.9522 − 696.6086j Ω | 1.03 mΩ | −1.24170 + 1.20142j Ω | 6.37 mΩ |
| Z₁ | 295.7084 − 696.3133j Ω | 1.03 mΩ | −1.24017 + 1.20063j Ω | 6.36 mΩ |
| W | −243.758 + 295.281j mΩ | 1.06 µΩ | +1.533 − 0.791j mΩ | 6.42 µΩ |
| C₁ | −0.44129 + 2.15002j µA | 0.884 pA | −8.27 − 70.09j pA | 0.053 pA |
| D₀ | 0.244852 − 1.356254j mA | 109 pA | +0.218 − 1.212j nA | 0.121 pA |
| D₁ | 0.244852 − 1.356349j mA | 109 pA | +0.218 − 1.213j nA | 0.121 pA |
| J₀ | 637.785 nW | 1.95 pW | +0.604 nW | 17.3 pW |
| J₁ | 638.002 nW | 1.95 pW | +0.604 nW | 17.3 pW |
| H | 11.4886 nW | 0.448 fW | +1.153 pW | 3.18 fW |

**All nine changes resolve under these numerical controls.** Add the
paired span to the change in the paired result when an air-filled
boundary replaces empty space. Require that sum below one third of
the smallest computed magnitude of the width effect. For W the air
term is 4.56 µΩ, even though the spurious shift at 40 mm is 986 µΩ.
Matching the meshes matters. Refining the wall alone moves H at 40 mm
by 27 pW, more than the effect of the narrower drive.

At either width the successive mesh comparisons in the replay pass
the site movement targets. The no-wall common current stays below
0.60 fA. The replay also checks both cross admittances for reciprocity,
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

To repeat the field solves with the Modern dependencies, run one BLAS
thread and use a separate output folder. The optional cache stores
fixed kernel integrations. All source responses and powers are fresh.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python -m experiments.sleeve.feed.study guide split graded wire fine \
    --out .build/feed --cache .build/site-cache
python -S -m experiments.sleeve.feed.check --folder .build/feed
~~~
