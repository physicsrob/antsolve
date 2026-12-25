# A feedline beside a pipe and a beam on a mast

Which way should the line go around the pipe? Which hole should take
the mast? Keep both ends of the line in place, or keep every rod on
the boom fixed, and solve again with the surrounding metal present.

These examples use the [surface solver](assemblies.md) in free space
with perfect conductors. Each source applies 1 V peak across a band
of continuous metal. The input impedance is defined at that band.
Run the commands from the source directory after
[installation](../README.md#install-and-run-the-optimizer).
First use needs a C++17 compiler on Linux or macOS.

## Ladder line beside a pipe

**The straight route gives the smallest change in tuner impedance
and the lowest imbalance at mid-height.** Both detours add clearance
in the middle, but they also move the line toward one of the arms.

[The model](../examples/feedline_routes.py) puts the ends of a doublet
at x = ±10 m, z = 15 m. The wire radius is 1 mm. The two legs are
50 mm apart, one at y = +25 mm and one at −25 mm. Rounded bends join
the arms to the line. The source spans 40 mm along +y at z = 1 m.
A floating, open metal tube of radius 10 mm runs from z = 2 to 14 m
at x = 0, y = 86 mm.

```sh
python examples/feedline_routes.py
python examples/feedline_routes.py --offset -0.30
```

The detour moves **both legs** along x. Two opposing arcs take the pair
out from z = 3 to 5 m. It runs straight to z = 11 m and returns by
z = 13 m. Either 300 mm detour adds 59.7 mm per leg. Midway up the line
the metal surfaces are now 295 mm apart. The minimum clearance is still
50 mm near the ends.

### What changes at the tuner?

At 7.1 MHz, compare the impedances at the 40 mm band at the tuner end
of the line. To isolate the effect of the pipe, subtract the bare result
for **the same route**. The last column is the magnitude of that complex
difference divided by the magnitude of the bare impedance.

| Route | Bare, Ω | With pipe, Ω | Pipe effect |
| --- | ---: | ---: | ---: |
| Direct | 357.79 − j932.74 | 357.85 − j931.99 | **0.0755%** |
| +300 mm | 345.43 − j914.97 | 342.21 − j909.91 | 0.6130% |
| −300 mm | 345.43 − j914.97 | 341.75 − j909.88 | 0.6419% |

Most of the tuner change is already present with the pipe removed.
The pipe has its smallest effect on the direct route, even though the
detours give the line more room along the middle of the run.

### Is the line balanced?

At z = 8 m, take both currents positive **up toward the arms**, with
the +y wire first. The common current per wire is
`Ic = (I1 + I2) / 2` and the differential current is
`Id = (I1 − I2) / 2`. Add complex currents before taking magnitudes.
The example prints the ratio as a fraction. The table shows percent.

| Route | Bare, magnitude of Ic/Id | With pipe, magnitude of Ic/Id |
| --- | ---: | ---: |
| Direct | 0 by symmetry | **0.0353%** |
| +300 mm | 0.9190% | 1.3559% |
| −300 mm | 0.9190% | 0.3050% |

The two equal-length detours give almost the same installed impedance.
Their current ratios differ by a factor of 4.4. The bend toward one arm
breaks the symmetry of the bare doublet. Reversing the detour changes how
that imbalance combines with coupling to the pipe. This is a reading at
one cross section. For current along the run, see the
[feeder study](feeder-site.md).

The default comparison uses level 2 on the wire, two azimuthal harmonics
on each conductor, 40 axial panels on the pipe and integration orders
10 and 7. With level 3, 60 panels and orders 12 and 9, the three impedance
changes are 0.0755%, 0.6135% and 0.6425%. Rotating the installation 180°
about z and restoring the wire and voltage conventions changes impedance
by less than 2 × 10⁻⁹ Ω. A grounded pipe would need a return path. For a
different nearby object, try a [wall and insulated line](insulated-doublet.md).

To vary one mesh setting, import `solve_case` and `REFINED` from
`examples.feedline_routes`. For example, the call
`solve_case(installed=True, **(REFINED | {"support_panels": 60}))`
changes the pipe mesh on the direct route.

## A three-element Yagi on a mast

The wanted station is on +x at 0°. A second station is at 135°, measured
toward +y in the horizontal plane. Define **rejection** as realized gain
at 0° minus realized gain at 135°. A higher value favors the wanted
station. A stronger rear lobe may point somewhere else.

With stock rods +70 mm gives better rejection when the separated
mast rises 100 mm above the boom. At 150 mm the choice is unresolved.
At 200 mm and on the welded drawing, −70 mm wins.

![Two mast positions and the effect of changing the height of the upper end](figures/mast-height.svg)

The [three vertical rods](../examples/installed_beam.py) are 360, 340
and 310 mm long, at x = −140, 0 and +140 mm respectively. Their centers
are at z = 0, y = 0. Each is an open tube of
radius 1 mm. The middle rod is continuous through a centered 14 mm
voltage band directed along +z. The metal boom runs from x = −210
to +210 mm at y = 40 mm, z = 0. Its radius is 6 mm.

In the separated drawing, the mast axis is at y = 68 mm. Its radius
is 8 mm and its ends are at z = −800 and +100 mm. The two axis positions
x = −70 and +70 mm leave a 14 mm air gap to the boom. The separated
model requires positive clearance. It omits brackets, insulating
supports, feed cable and earth.

```sh
python examples/installed_beam.py --refine
python examples/installed_beam.py --refine --mast-top-mm 200
```

### What changes at 435 MHz?

The `--refine` setting uses axial level 2, azimuthal order 2 and
integration orders 10 and 7. Gains are realized dBi and both SWR
and mismatch loss use a 50 Ω reference. The rear peak
search covers **90° through 270°**, including both endpoints. It starts
at 3° spacing and refines brackets around the local peaks. The mast
current is the magnitude of the peak phasor at z = −300 mm, with +z
positive.

| Metal present | SWR | 0° | 135° | Rejection, dB | Rear peak and bearing | Mast, mA |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Rods | 4.65 | 6.37 | −6.40 | 12.77 | −2.64 at 180.0° | — |
| Rods and boom | 4.51 | 6.44 | −6.52 | 12.96 | −2.71 at 180.0° | — |
| Add mast at −70 mm | 4.49 | 6.19 | −7.63 | 13.82 | −2.73 at 179.1° | 3.13 |
| Add mast at +70 mm | 5.16 | 5.97 | −8.66 | **14.63** | −3.47 at 184.2° | 2.11 |

At +70 mm, rejection improves by 0.81 dB while the match gets worse.
If matching matters, [choose the rod lengths with the mast in place](installed-yagi.md).

Move only the upper end of the mast. At 150 mm above the boom the
two positions are within 0.1 dB and refining the mesh changes their
order. Leave that choice open. At 200 mm the −70 mm position wins
by **16.6 dB**. In that position the mast contributes a vertical
field at 135° about 92% as large as the field from all the other
conductors combined and 176° out of phase with it. Compute the two
contributions from **one coupled solve**. Removing the mast also
changes the rod currents.

```python
from cmath import phase
from math import degrees, sqrt
from antsolve.solvers.joint import fields
from examples.installed_beam import beam, solve

parts = beam(boom=True, mast_x_mm=-70, mast_top_mm=200, level=2, m=2)
state = solve(*parts, order=10, mutual_order=7)
ray = [[-sqrt(0.5), sqrt(0.5), 0]]
mast = fields.far(state.currents[-1:], state.k, ray)[0, 2].item()
rest = fields.far(state.currents[:-1], state.k, ray)[0, 2].item()
print(abs(mast / rest), degrees(phase(mast / rest)))
```

For the near tie use `mast_top_mm=150` at each x position and
compare `level=2` with `level=3`. Call `summarize(state)` from the
same module for the two station gains.

### What if the mast is welded to the boom?

The [welded tee](../examples/bonded_mount.py) brings the mast to
y = 40 mm, reduces its radius to 6 mm and spans z = −800 to 0 mm. Metal
current can flow across the seam. This changes the shape as well as
the electrical connection. A real clamp would need its own dimensions
and contact model.

```sh
python examples/bonded_mount.py -70 --level 2 --m 2 --around 12 --axial 2 --order 10 --mutual-order 7
python examples/compare_mounts.py
```

| Drawing | Rejection at −70 mm | At +70 mm | Change from −70 to +70 across refinements |
| --- | ---: | ---: | ---: |
| Separate, top +100 mm | 13.82 dB | **14.63 dB** | +0.77 to +0.89 dB |
| Welded tee | **13.70 dB** | 12.93 dB | −0.78 to −0.75 dB |

[The comparison](../examples/compare_mounts.py) varies the axial
resolution, azimuthal order and integration orders
one at a time. The tee also varies the number of sides and axial panels.
The decision rule here requires more than 0.3 dB advantage throughout
and at most 0.2 dB spread in the paired difference. Both drawings pass
and favor opposite positions. Establish which drawing fits the hardware
before choosing a hole.

For a feed cable that also carries exterior current, see the
[whip and routed coax](roof-coax.md). These are numerical comparisons.
[Published measurements](accuracy.md) cover different antennas.
