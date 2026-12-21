# Reading the experimental markers in Figure 5

I read the [March 1981 scan, PDF page 46](https://archive.org/download/radioelectronice00unse_6/radioelectronice00unse_6.pdf#page=46)
before seeing any solver output. The source is Popovic, Djordjevic and Kircanski,
*The Radio and Electronic Engineer* 51(3), printed page 144, Fig. 5, the vertical
monopole of Fig. 4(a). The caption groups **two symbols per condition**.
The letters G and B on the plot distinguish the ordinate families. The printed
theory curves supplied no data points.

| Condition | G (conductance) | B (susceptance) |
| --- | --- | --- |
| Bare | ○ open circle, 11 | + plus, 13 |
| Partially coated | ● filled circle, 13 | × diagonal cross, 12 |

Each row in [readings.csv](readings.csv) represents one visible symbol.
`Y_mS` gives the component named in that row. I read the center of each circle or
intersection of each cross independently. The abscissas are paper positions in
MHz. The instrument frequencies are unknown. In particular, pairing G and B by
row number or rounding them onto a common grid can move points across a steep
slope.

## What the marks resolve

| Condition | First observed downward B sign change, MHz | Outer bracket, MHz | Largest marked G, mS | Frequency of that mark, MHz |
| --- | --- | --- | --- | --- |
| Bare | 496.8 to 549.1 | 484.7 to 561.2 | 31.52 [31.17, 31.86] | 556.2 [546.2, 566.1] |
| Coated | 499.6 to 547.7 | 488.9 to 558.4 | 32.41 [32.07, 32.76] | 500.3 [490.3, 510.3] |

Both B signs at each bracket's endpoints survive the reading intervals.
Assuming continuity, each pair brackets a zero. Even the center-to-center
brackets overlap, so the direction of the zero shift remains unresolved.
The outer brackets include the horizontal reading intervals. The highest marked
G occurs about 56 MHz lower with coating (36 to 76 MHz lower by subtracting the
outer endpoints). The true peak may fall between samples.

## Reading intervals and overlaps

[trace.py](trace.py) records zero-based pixel centers from the top left of the
3147 × 4510 page mask, x rightward and y downward. Independent least-squares
fits of tick positions against labels give `x = 1.413571 f_MHz − 26.2143` and
`y = 3164.6515 − 37.812121 Y_mS`. The frequency fit uses six labeled ticks after
the axis break. A plus merges with the 0.9 GHz tick. The vertical fit uses all
ten ticks from −10 through 35 mS. Maximum absolute residuals are 2.36 and
1.73 pixels respectively.

For each coordinate I allowed the marker's ink half-span, rounded up to
9 pixels for circles, 10 for × and 12 for +. I added the largest fit residual
rounded up and two pixels for tick half-width, giving a further 5 pixels on x
and 4 on y. Bounds round outward. These conservative intervals describe reading
the printed graph only. No experimental error estimates are available from the
markers. Decimal places preserve the calibration calculation.

- `clear` means the symbol and center are distinct, including where a curve
  touches the symbol. Both high G marks and the downward sign changes are clear.
- `overlap` adds one local line width (7 pixels). The bare plus near 900 MHz
  touches the tick. The filled marks near 950 and 1000 MHz merge with other
  ink, and the last touches the bare plus below it. Their attribution is less
  secure. The extra margin covers placement only.
- I found no separate open circles at the rightmost two positions and no
  readable × by the 0.8 GHz label. Those rows are absent.

## Reproduction

The PDF SHA-256 is
`746b369582c9b9ee11a1675ab6d057bedba5091657557f08a321d926ba686ab8`.
Run from the checkout root with Python 3.10 or newer. Omitting `--check`
regenerates the CSV from the transcribed coordinates.

```sh
python3 experiments/lab/belgrade/trace.py --check
```

For a source check, save the linked PDF locally as `journal.pdf` and use
Poppler to extract its original mask. The optional check samples each tick
and probes the center, four axial positions and four diagonal positions of
each symbol. It can detect coordinate or shape mismatches. Resolving the
legend, merged ink and missing points still requires visual inspection.

```sh
mkdir -p .build
pdfimages -f 46 -l 46 -jp2 journal.pdf .build/page
python3 experiments/lab/belgrade/trace.py --check --mask .build/page-002.pbm
```
