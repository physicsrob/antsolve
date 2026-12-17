# When does a wire end make contact?

**Use the expanded segment endpoints at working precision.** Two 5 m verticals 20 nanometres apart in base height produce the same printed wire coordinates and radically different input impedances. Both [the reconstructed January 1981 code](../printed/) and [NEC2DX with fixed-column blank-as-zero reads](../lineage/) exhibit this discontinuity. It tests compatibility with a numerical threshold. It says nothing about the physical validity of a near-touching antenna.

The three fixed-column decks use five 1 m segments, 2 mm wire radius, `GE 1`, perfect ground (`GN 1`), 15 MHz and a one-volt drive on segment 1. All three echo the base at 0.00100 m and the top at 5.00100 m.

| Actual base height | First connection number | First segment length | Input impedance |
| --- | ---: | ---: | ---: |
| [0.00099999 m](edge-inside.nec) | 1 | 1.00100 m | 40.1320 + j23.6986 Ω |
| [0.00100000 m](edge-nominal.nec) | 0 | 1.00000 m | 54.7348 − j2567.85 Ω |
| [0.00100001 m](edge-outside.nec) | 0 | 1.00000 m | 54.7348 − j2567.85 Ω |

The middle row looks surprising. [WIRE, WI29–56](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=360) generates each successive endpoint using the previous coordinate and the segment step. [CONECT, CN30–46](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=85) recomputes length from the resulting endpoints. On these GNU builds `(0.001 + 1) − 0.001` in binary64 gives 0.9999999999999999. Multiplying by 0.001 gives 0.0009999999999999998, just below the base height. A 1 m horizontal segment at z = 0.001 m has exactly unit length and both ends meet the grounding test.

## GE and GN control different decisions

Changing just the `GE` integer on a vertical starting at z = 0 gives these [results](results.tsv). The same `GN 1` card supplies the ground model for all three solves.

| GE | Ground notice | Image interpolation notice | First connection | Input impedance |
| ---: | --- | --- | --- | ---: |
| −1 | yes | no | open | 54.7446 − j2566.35 Ω |
| 0 | no | no | open | 54.7446 − j2566.35 Ω |
| 1 | yes | yes | self | 40.1093 + j23.5559 Ω |

* **Ground test.** For `GE 1` let t be 0.001 times the original segment length. [CN40–76](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=85) reports below ground for z ≤ −t. For −t < z ≤ t, it sets the endpoint’s height to zero and stores the segment’s own positive number. Two grounded ends on one segment trigger the in-plane diagnostic. Reversing the vertical and moving the drive to segment 5 moves the self-link to the opposite end and preserves the printed impedance.
* **Ground takes precedence.** In `pair-minus` and `pair-zero` two wires meet on the plane and link to each other. In `pair-plus` each touching end links to its own image. The image interpolation notice is conditional wording printed even for an elevated wire.
* **Snap after segmentation.** In `near-plus` the base moves from 0.0006 m to zero and the first segment grows to 1.0006 m. The other four keep their original boundaries. A two-card control reproduces all [five segment and current rows](segments.tsv) and 40.1229 + j23.6415 Ω. Dividing the adjusted length equally across five segments gives 40.1216 + j23.6403 Ω.
* **Symmetry.** [REFLC](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=312) generates the reflected copies before [CN16–26](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=85) adjusts cell size. With a z reflection, `GE 0` reports two segments, one per cell, flag 2. `GE -1` doubles the cell size to two and clears the flag. `GE 1` stops at reflected segment 2 below ground. With z and x reflections, `GE -1` changes the cell size from one to two out of four and retains flag 2. The ordered tags remain 1, 11, 21, 31. The x-only reflection retains one segment per cell and flag 1 under `GE 1`.

## Ordered wire junctions

[CN48–91](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=85) scans the other segments cyclically, starting at the next segment. It tests the first end then the second on each. The first hit within t uses the sum of absolute coordinate differences. Positive indices connect opposite ends, negative indices connect like ends. Zero means open. The tolerance belongs to the **querying segment**.

* For 1 m segments a 1 mm single-axis gap connects, 1.001 mm stays open. The equal-length gaps in `gap-axis` and `gap-skew` both span 0.9 mm in Euclidean distance. Only the first connects. The skew separation sums to 0.54 + 0.72 = 1.26 mm.
* A middle crossing creates no connection. Splitting both wires at the crossing gives the signed junction `1 -2 3 -4`. Signs in that junction list identify endpoint 1 (negative) or 2 (positive). [CN180–231](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=87) follows the continuation cycle and assigns the mean position before [DATAGN](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=98) computes centers and angles. Explicit controls match all printed segment fields for both the two-end mean of 0.4 mm and the three-end mean of 0.3 mm.
* **Input order can change termination.** A 1.5 mm gap between 1 m and 2 m segments admits only the longer segment’s query. Short first, the longer segment points back to segment 1 and the shorter remains open. [CN195–202](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=88) skips the lower index. Swapping only the GW records makes the walk reach zero and print `CONNECT - SEGMENT CONNECTION ERROR FOR SEGMENT    0`. Both decks end at geometry. Neither requests a numerical solve. Preserve the directed links and stop diagnostic before constructing a solver graph.

## Replay and scope

The [46 fixtures](__init__.py) use at most five segments. Only the twelve simple verticals request a matrix. Twenty-eight geometry-only jobs end normally. Six expected stops return process status zero, distinguished by the diagnostic, missing EN echo and missing runtime trailer. All 46 pairs agree from structure specification onward after [excluding timing records and trimming trailing spaces](../historical/replay.py). The runner checks no disk matrix was used. It stores isolated raw listings and process statuses in a fresh directory.

Use Python with NumPy and the trusted builds linked above. The [offline tests](../../tests/test_joins.py) use no native executables.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -m unittest tests.test_joins
python3 -m compatibility.joins.replay --printed .build/printed \
  --control .build/lineage/build/nec2dx-bz/nec2dx-bz \
  --output .build/joins --check
```

The [candidate column](results.tsv) checks only the existing interpreter and [endpoint decoder](../geometry.py). Five full execution plans (`plan-links`) and ten GE 0 prefixes (`prefix-links`) reproduce the native signed continuation numbers. Six `prefix-only` cases reach GE with ground checks deferred. The other 25 stop at unsupported GE, GX or XQ combinations. The candidate never solves a model here. The study leaves surface joins, saved geometry, tapered wires and general malformed junctions open.
