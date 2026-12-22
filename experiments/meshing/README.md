# Selecting a mesh for a fixed antenna

**Use a mesh study to test specific measurements. Keep the cuts fixed when tuning geometry.** On eight familiar layouts, none of the four initial candidates kept both impedance and directional gain within 1% across all the extra checks. In a follow-up with fresh starting meshes, a search that doubled the counts met a 5% request on all eight and reported all eight as unresolved at 1%. Those decisions survived a new set of checks on local cut placement.

The [wire solver](../../docs/design.md) and [optional selector](../../docs/meshing.md) ship in `antsolve.design`. This experiment runs from the checkout and uses NEC-2 by default. All archived results below use this default. A stability request measures changes on specified meshes and directions. It supplies no bound on physical error.

To select a different method, pass `solve=method.solve` to `optimize_mesh` and use the same bound method on the selected mesh. Pass any physical components separately as `loads=...` so their terminals follow the fixed layout through the probes. The [loaded dipole study](../solvers/study.py) performs a fresh geometry search with both methods and checks the chosen lengths on an unused mesh. It keeps the stability warning when the trial budget runs out.

The [architecture review](../../docs/wire-review.md) explains which operations moved into the package. Its [threshold replay](evidence/thresholds.csv) also tests intermediate requests on these saved measurements. At 2%, all eight increment searches passed their own checks and failed extra checks with different cut placements and counts.

## Try it on the line to the shack

The [existing doublet](../design/antennas.py) has two separate feeder conductors, one voltage rise across the shack terminals and a guide 11 m above ground. The example deliberately asks for tighter agreement than the budget delivers.

```python
from antsolve.design import Soil, mesh_for, solve
from experiments.design.antennas import doublet
from antsolve.design import optimize_mesh

wires, source = doublet()
soil = Soil(13, 0.005)
hz = (7.1e6, 14.2e6, 28.4e6)
initial = mesh_for(wires, source, max_length_m=0.85)
study = optimize_mesh(
    wires, source, mesh=initial, frequency_hz=hz, ground=soil,
    directions=[(60, 15)], stability=0.01,
)
print(study.met, study.unresolved, study.stop)
print(study.selected.impedance, study.selected.gain)
print(study.solution.impedance_ohm)

# Check a different guide position on exactly the same fractional cuts.
moved = solve(*doublet(guide_x=1), mesh=study.mesh, frequency_hz=hz, ground=soil)
print(moved.impedance_ohm)
```

Expect a `StabilityWarning` and a usable 236-segment result. The first impedance is about 396.79 − j1128.85 Ω. The search used ten batched solves. For the returned mesh, the largest impedance change is **2.27% at 7.1 MHz** and the largest gain change is **3.49% at 28.4 MHz**. Both arose when refining the ordinary conductors alone. The changes apply only to the original guide position. Repeat the study to assess the moved geometry.

* A pair in `directions` means (azimuth, elevation) in degrees. Omit it to test impedance alone. Use complex impedance in ohms and linear total gain. Each change is `abs(b-a)/max(abs(a),abs(b))`, with zero for two zeros. This relative measure can be severe at nulls. Use the maximum across all requested samples, with a separate result per measurement.
* The [search](selection.py) fixes the terminals and total voltage. Each trial changes ordinary counts only, drive parts only or both. Each child of the drive receives its share of the peak voltage. By default each step doubles the counts. Try `growth="increment", max_solves=13` for successive integer multiples of the seed. A batched solve counts once regardless of frequency count. The default limits are 10 calls and 512 segments per mesh. The segment limit also applies to comparison meshes.
* The first passing candidate wins. A comparison mesh needs its own complete set of probes to win. On exhaustion the study warns and returns the candidate with the smallest worst change among complete checks. Ties favor the smaller mesh. Failed probes invalidate a check. If no check completes, expect a warning, the earliest usable result and no assessed changes. No usable solve raises an error. Invalid user inputs raise directly.
* `study.trials` records calls, raw measurements and failures. `study.checks` records the limiting change for each candidate. `factor` multiplies the initial ordinary counts and `parts` gives the actual number of drive segments. `study.met` covers only the search comparisons. Use `study.unresolved`, `study.selected` and `study.stop` to inspect the outcome. The supplied `Solution` is for inference. Use `study.mesh` with the original trainable geometry in a fresh `solve` for derivatives.
* Each trial after the seed uses `mesh.subdivide(wire_factor=..., drive_factor=...)` on the seed. A numerical node contact on a particular set of cuts rejects that trial. The [contact test](../../tests/test_meshing_client.py) shows how the search can recover on a finer mesh. Physical intersections and invalid inputs still raise immediately.

## Which stopping rules held up?

We used the starts and previously [selected dimensions](../design/results.md) of a dipole, Yagi and routed doublet, with the doublet repeated in free space. The layouts are related. These comparisons give no estimate of performance on unseen antennas. All use the existing double-precision CPU solver. The [independent reconstruction](rebuild.py) places the drive first, uses a separate wire record for every passive segment, and solves each frequency individually. It shares the numerical kernel.

### Initial study

We committed the [protocol](protocol.md) at `50b749d` and [choices](evidence/choices.csv) at `201e498` before testing each candidate on [additional cuts](evidence/replay.csv). The first rule refined everything at once. The second also varied the drive and ordinary cuts separately. Each stepped through integer multiples. The [raw search](evidence/search.csv) includes all four candidates and their comparisons, so we can count actual calls through each stopping decision.

| Requested measurements | Target | Rule | Met during search | Returned mesh passed all extra checks | Batched solves across 8 |
| --- | ---: | --- | ---: | ---: | ---: |
| Impedance and gain | 1% | Together | 4/8 | 0/8 | 34 |
| Impedance and gain | 1% | Separate | 1/8 | 0/8 | 104 |
| Impedance and gain | 5% | Together | 8/8 | 0/8 | 23 |
| Impedance and gain | 5% | Separate | 8/8 | 2/8 | 68 |
| Impedance alone | 1% | Together | 8/8 | 0/8 | 33 |
| Impedance alone | 1% | Separate | 1/8 | 0/8 | 104 |
| Impedance alone | 5% | Together | 8/8 | 4/8 | 22 |
| Impedance alone | 5% | Separate | 8/8 | 6/8 | 62 |

The [extra checks](evidence/verification.csv) displaced interior cuts at fixed counts, refined the ordinary conductors or the drive alone by two steps, and tested a common sixfold mesh. At 1%, even the best of the 32 layout and candidate combinations missed the joint target. At 5%, the fourth candidate would have passed on every layout. Every unresolved choice also failed at least one extra check.

**Evidence stays with the geometry.** On the doublet above soil, the 98-segment result passed the 5% impedance checks with a maximum change of 4.22%. Moving the guide from x = 3 m to x = 1 m raised that change to 7.95% on the same cuts. Repeating the separate study chose 147 segments and the additional checks gave 2.93%.

### Step size and local changes

The [follow-up](confirmation.md) at `cc0e4bd` changed the starting counts using fresh length limits. We saved [measurements](evidence/steps.csv) and [decisions](evidence/paths.csv) at `b32cef3` before evaluating [local cut moves and new counts](evidence/placements.csv). Doubling also skips the third candidate and permits larger trial meshes. This compares two whole strategies.

| Target for both measurements | Growth | Met during search | Passed new checks | Solves across 8 | Largest trial |
| --- | --- | ---: | ---: | ---: | ---: |
| 1% | Increment | 0/8 | 0/8 | 104 | 295 |
| 1% | Double | 0/8 | 0/8 | 80 | 472 |
| 5% | Increment | 8/8 | 8/8 | 68 | 236 |
| 5% | Double | 8/8 | 8/8 | 74 | 472 |

At 5%, doubling reduced the [largest follow-up change](evidence/confirmed.csv) from 4.66% to 3.88%. It required larger dense solves. We also applied the original checks to these newer meshes [after seeing the results](evidence/steps_verification.csv). At 5% the increment strategy survived on six layouts and doubling on eight. Some of those comparisons overlap the doubling search. The [raw replay](evidence/steps_replay.csv) is a sensitivity check. Both independent reconstructions on uniform cuts agreed with the original solves within 4.74 × 10⁻⁹ relative on impedance, gain and power.

**Which end of the feeder?** We halved the terminal-adjacent passive segment on each conductor by moving one boundary, then repeated at the opposite ends next to the arms. No endpoints or counts changed. At 177 segments on the starting doublet over soil, the largest joint change was 2.10% at the shack versus 2.43% at the arms. At 236 segments it was 1.67% versus 1.21%. The relative move is the same but the distances in metres can differ. This test alone gives no consistent priority to one end.

## What the power check caught

On the starting **free-space** doublet with 98 segments, impedance changed at most **4.03%** across the original additional meshes. At 28.4 MHz, gain changed by **9.84%** and the sphere integral was **0.95358 mW** for **0.84514 mW** accepted, an excess of **12.83%**. At 49 segments the excess reached 23.74%. With the new starting counts, the 177- and 236-segment returns had excesses of 5.00% and 2.89% at the same frequency.

The [first](evidence/energy.csv) and [second](evidence/steps_energy.csv) audits compare signed far minus accepted power separately from the difference between order 24 and order 48 integration. Across all 80 records the absolute quadrature change divided by accepted power stayed below 5 × 10⁻¹⁵. Angular sampling at those orders does not explain the excess. Short segments and unequal lengths stress the existing calculation. The measurements do not identify a unique cause. Power flowing into soil remains outside this free-space test.

## Reproduce the measurements

Use Python with the package dependencies in the repository root. The original run used Python 3.12.3, NumPy 2.5.5 and PyTorch 2.13.0+cpu. `make test-meshing` runs fast checks, including independent verification of the decisions from the archived observations. The following commands repeat the numerical work in a new directory. Byte agreement is specific to the numerical environment.

```sh
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
py=.venv/bin/python
make test-meshing PY="$py"
out=$(mktemp -d)
"$py" -m experiments.meshing.search "$out"
"$py" -m experiments.meshing.verify "$out"
"$py" -m experiments.meshing.energy "$out"
"$py" -m experiments.meshing.steps "$out"
"$py" -m experiments.meshing.confirm "$out"
"$py" -m experiments.meshing.energy --steps "$out"
"$py" -m experiments.meshing.verify --steps "$out"
"$py" -I -S experiments/meshing/thresholds.py "$out"
for f in experiments/meshing/evidence/*.csv
do
    cmp "$f" "$out/$(basename "$f")" || exit 1
done
```
