# Plot output in the NEC2DX profile

Use `PL` in a free-field deck to write currents, fields or gains to
`PLTDAT.NEC`. The January 1981 fixed-column reader has no `PL` card.
Changing the listing layout leaves the output files unchanged.

To plot total gain against θ, put `PL 3 1 0 3` before `RP`. In Python
read the file from [`run.artifacts`](backend.md#saved-systems-and-external-outputs).

```python
from antsolve import simulate

run = simulate("""CE Three samples of a dipole pattern
GW 1 7 0 0 -.25 0 0 .25 .001
GE
FR 0 1 0 0 299.8
EX 0 1 4 0 1
PL 3 1 0 3
RP 0 3 1 0 0 0 45
EN
""")
for row in run.artifacts["PLTDAT.NEC"].splitlines():
    theta, gain_db = map(float, row.split())
    print(theta, gain_db)
```

Expect rows at 0°, 45° and 90°. The axial null at 0° gives the
[gain floor](normalized-reports.md#signed-power) of **−999.99 dB**.
Each `PL` replaces the four selectors, leaving sources, loads and
observations active. Rows append in listing order. Use a fresh
directory for [command-line output](cli.md#read-and-write-files).

## Selector meanings

| Request | Rows |
| --- | --- |
| `PL 1 i` | One row per printed wire current after `PT` selection. Set `i` to 1 for complex current in A, 2 for magnitude and phase in degrees or 0 to omit wire rows. `PT 2` receiving summaries supply no wire rows. |
| `PL 1 i j` with `j` set | After any wire rows, `j` = 1, 2 or 3 gives complex X, Y or Z surface current density in A/m. Use 4 for all three. |
| `PL 2 i j k` | Cartesian `NE` or `NH` data. Set `k` to 1, 2 or 3 for the X, Y or Z coordinate in metres. Zero selects X. Set `j` to 1, 2, 3 or 4 for X, Y, Z or all field components. Use `i` = 1 for complex values or 2 for magnitude and phase in degrees. E uses V/m and H uses A/m. |
| `PL 3 i j k` | Ordinary `RP` rows. Set `i` to 1 or 2 for θ or φ in degrees. Set `j` to 1 or 2 to write the angle and the θ or φ field magnitude and phase in degrees. Set `k` to 1, 2 or 3 to write the angle and first, second or total gain in dB. |

Selecting both field and gain writes two rows per direction, field
first. Range, polarization basis and power or directive gain follow
the ordinary `RP` row. A [normalized table](normalized-reports.md)
leaves that row unchanged. `RP 1` skips plot output.

## Empty grids and average-only patterns

In Python `run.artifacts.get("PLTDAT.NEC")` returns `None` if the deck
never opened the file and `b""` if it opened the file but wrote no
rows. Try these replacements for the `PL` and `RP` cards above.

| PL card | Observation card | Plot rows | Bytes |
| --- | --- | ---: | ---: |
| `PL 2 2 4 1` | `NE` | 0 | 0 |
| `PL 2 2 4 1` | `NE 0 1 1 1 .1 0 0` | 1 | 183 |
| `PL 3 1 0 3` | `RP 0 3 2 2 0 0 45 90` | 0 | 0 |
| `PL 3 1 1 3` | `RP 0 3 2 1502 0 0 45 90` | 0 | 0 |
| `PL 3 1 0 3` | `RP 0 3 1 2 0 0 45 90` | 3 | 159 |
| `PL 3 1 0 3` | `RP 0 3 2 1 0 0 45 90` | 6 | 318 |

A zero near-field count leaves only the field heading in the listing.
On a two-dimensional `RP` grid, averaging digit 2 suppresses ordinary
rows. Option `1502` still prints six normalized gains. A single φ cut
disables averaging, so all three samples reach the file. Other valid
selectors that give no rows include `PL 2 2 5 1`, `PL 3 1 0 4`,
`PL 4` and `PL 5`.

## Unit 8

Set the second integer of `GE` to 1 or 2 for a wire geometry dump.
Before the first `PL`, geometry rows go to `fort.8`. Later dumps
append to `PLTDAT.NEC`. A `PL 1` selection active at `NX` requests the
next job's wire geometry even with a bare `GE`. The reader then clears
the selectors. Add another `PL` to plot that job's solution.

Each geometry row gives the wire segment center (X, Y, Z) and length
in metres, elevation and azimuth in degrees, radius in metres, previous
connection, absolute segment number and next connection. In the
[plot file](../antsolve/plots.py) each real value occupies 26 columns,
each complex value 54 and each integer 12. The file keeps more digits
than the listing.
