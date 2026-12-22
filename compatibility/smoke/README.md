# Twelve NEC-2 smoke tests

Start with **half.nec**, a center-fed dipole in free space. The 21 segments span
0.5 m with 1 mm wire radius. At 299.792458 MHz the reference prints
**84.8163 + j48.0086 Ω** and a peak of **2.18 dBi**. The frequency label rounds
to 299.79 MHz. Keep the full input frequency when solving.

Unzip `nec2dx-smoke.zip` into an empty folder. Run your solver once per free-field
file in `decks/`. Save listings in a separate folder as `NAME.out`. Keep each
sweep in one run. The kit needs no Antsolve installation. Compare directly with
[expected.csv](expected.csv) or use the optional [checker](check.py) with
Python 3.10+ on NEC2DX-style listings.

```sh
sha256sum -c SHA256SUMS
python3 check.py /path/to/reports half loaded
python3 check.py /path/to/reports
```

## What to look for

| Deck | Check |
| --- | --- |
| half, loaded | Adding 12 Ω and 5 nH in series at the center changes the impedance to 96.8163 + j57.4269 Ω. |
| folded, phased | Four joined wires form the folded dipole. The two simultaneously driven dipoles in phased have feeds on absolute segments 11 and 32. |
| monopole, inverted_v | The monopole touches perfect ground. Both arms of the inverted V stay above it. |
| horizontal_g1, horizontal_g0, horizontal_g2 | The same 20 m wire sits 4 m above ground at 7.15 MHz. Perfect ground, reflection coefficients and Sommerfeld–Norton ground give 18.7237, 41.9618 and 49.771 Ω resistance respectively. |
| fr_rp | Three feed rows and three patterns at 200, 250 and 300 MHz. |
| fr_xq_rp | XQ executes all three frequencies. The following RP produces just the 300 MHz pattern. |
| fr_xq_fr_rp | Repeating FR after XQ starts the sweep again. Expect six feed rows and three patterns. |

For `horizontal_g2`, NEC2DX requires a fresh ground grid. In a new working
directory run its matching `somnec2d` with `13.0 0.005 7.15 0` and a newline on
standard input. Run NEC2DX there with the resulting `SOM2D.NEC`. A solver
with internal grid generation can use the deck directly. Record an unsupported
ground option explicitly if your solver lacks that model.

## Reading the results

The CSV preserves listing order. Each row records the last execution card and
printed frequency in MHz. A frequency row marks a heading. A feed row gives
the wire tag, one-based absolute segment and active impedance R + jX in ohms.
An RP row gives the direction count and total power gains at the zenith, along
+x and at the highest sampled value. The `-999.99` code marks a null floor.

The checker reads only those sections, verifies the angular grid and its order,
and requires the EN echo and runtime trailer. Exit 0 means the selected printed
numbers and events match exactly. Exit 1 reports differences or unreadable
reports. Check the first mismatch per case. These observations describe one
Fortran build. Full listing compatibility and physical accuracy require
additional evidence. The kit sets no numerical acceptance tolerance.

## Reference and regeneration

This kit uses the archived [NEC2DX double-precision Fortran port](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2dx_src.zip)
with 2002 build notes. The build adapts the timer and include filename.
The ZIP contains generic inputs, measurements and the checker. Its
`reference.json` records source and executable hashes, compiler flags, grid
digest and listing hashes excluding timing lines. No solver is bundled.

From the Antsolve repository root, verify the archive offline with
`python3 -m compatibility.smoke.kit`. To reproduce both files from the pinned
build, use a fresh output directory. The replay requires the same build
manifest as the archived GNU Fortran run, including executable hashes.

```sh
python3 -m compatibility.smoke.kit --build .build/reference --out .build/smoke
cmp .build/smoke/expected.csv compatibility/smoke/expected.csv
cmp .build/smoke/nec2dx-smoke.zip compatibility/smoke/nec2dx-smoke.zip
```
