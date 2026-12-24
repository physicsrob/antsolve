# Reading NEC-2 ground-wave reports

The [independent reader](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/ground_wave_reports.py) checks the cylindrical fields printed by a voltage-driven wire job with `RP 1` and zero in its fourth integer field. Its `ground_wave` table retains the job, RP control number, frequency in MHz and original column labels.

Each row is 102 columns wide. RDPAT format 43 prints these nine quantities in order.

| Columns | Quantity | Units |
| --- | --- | --- |
| 4–12, 15–21, 24–32 | Horizontal radius ρ, azimuth φ, height Z | m, degrees, m |
| 37–47, 50–56 | Eθ magnitude and phase | V/m, degrees |
| 60–70, 73–79 | Eφ magnitude and phase | V/m, degrees |
| 83–93, 96–102 | Radial E magnitude and phase | V/m, degrees |

The reader checks separators and units, retains numeric fields for comparison and checks their printed precision separately. It requires one grid per requested frequency. A later RP can reuse the previous solution. A zero count in either grid dimension means one. Z varies fastest, with no 90° cutoff because Z is a height. The reader compares coordinates and row order against the echoed card.

## Historical checks

The [test299 wire](../tests/fixtures/public/test299.nec) uses a default frequency count of one and a single point at ρ = 1,000 m, φ = 0° and Z = 1.5 m. January 1981 and NEC2DX both print 1.2840 × 10⁻⁹ V/m and −17.01° for Eθ. The Sun-4 archive prints 1.2348 × 10⁻⁹ V/m and −17.06°. Each result is checked against its own listing.

The original comparison also read the ground-wave section alone from [guide 3](../tests/fixtures/public/guide01-04.nec). Its 100,000 m radius consumes the entire nine-column field. It covered only the ten cylindrical field rows in that job.

Run `python -m unittest tests.test_ground_wave` to check the corresponding solver behavior.

The finite-ground excerpts come from a small control in the January 1981 and NEC2DX builds. This deck works with both historical readers.

```text
CE Cylindrical RP1
GW  1    7  -0.42000  -0.07000   0.30000   0.21000   0.27000   1.24000   0.002
GE
GN  0    0    0    0  13.00000   0.005
FR  0    1    0    0 149.90000  10.
EX  0    1    4    0   1.
RP  1    3    2    0   1.25000  15.00000   0.75000  37.50000 100.
EN
```

Five controls ran in each primary build. The base case, a perfect-ground variant and a free-space variant each gave six rows. Changing the FR count to two yielded two six-row grids. Adding `RP  1    0    0    0   2.00000  26.00000   0.00000   0.00000 300.` before EN yielded one further point with no additional feed solution. The checks establish report structure and control binding. Field agreement is scored separately.
