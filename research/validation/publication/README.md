# Rebuild the antenna validation reports

Both editions start with the same overview of errors. The
**22-page catalog** gives each of the 18 experiments its own page,
followed by the ranges, cylinder and box readings and definitions.
The **seven-page summary** uses the same measurements and selects
representative readings from each experiment. Follow an experiment
name from the overview to find its setup, solver models and results.

## HTML and data

From a Git checkout, run the following with Python 3.10 or newer.
The calculation is local and uses the standard library. It replays
recorded solves, so no field solver or simulation executable is needed.

```sh
python -S -m research.validation.publication --html-only
```

The default directory is `.build/accuracy-report/`. The two HTML
documents contain their figures and styles. The `reconstructed.csv`
file contains [the joined table](../reconstruction/README.md) with
the earlier and current Modern values beside the same external
solver runs and measurements. The CSV contains 487 rows, including
repeated observations for alternative models. The report also draws
on the [sphere](../expanded/sphere-map.csv), [scattering](../expanded/cube.csv)
and [split specimen](../split/README.md) records.

The `cylinder-controls.csv` file gives the [ten upper
crossings](../coaxial/height.md) in centimetres and the [twelve complex
impedances](../coaxial/README.md#a-projecting-pin-and-a-flat-metal-base)
as paired resistance and reactance rows in ohms. The last three
columns separate the gap drive over an infinite plane, the coaxial
feed over the same plane and the coaxial feed on a disk. The overview
keeps the first of these three predictions. The [peak resistance
test](../coaxial/peak.md) uses a second graph from the same study.

The `square-comparisons.csv` file gives [two ground representations](../square/wire.md)
for the same twelve rods in each of the three programs. The 36 rows
include complex equivalent dipole impedances. The original joined
file preserves the earlier NEC-2 and OpenNEC image results next to the
new Modern square. Use the square comparison for like ground shapes.
The blank power ratios in Modern's rows indicate that only the
absolute imbalance bound was retained, over three drive widths.

The `disk-comparisons.csv` file pairs the [14 previously reserved
measurements](../monopole/results.md) with 19 predictions and controls
each. The 266 rows include signed impedance errors at three reference
planes. Filter by `variant=nominal` and the three named solvers to
recover the reflection table. The four [previously studied rods](../monopole/results.md#four-previously-measured-125-mm-rods)
use a separate impedance table. The two experiments share a laboratory.
Bold ranks the observed error even if the grid fails the independent
power check. The overview and experiment pages flag those failures.

## Tagged PDF

Use Python with `beautifulsoup4` and `pikepdf`, Poppler's `pdftotext`,
Node.js with the Playwright package and Chromium, and the Noto Sans,
Liberation Sans and Liberation Serif fonts. Chromium opens only local
HTML with network access disabled.

```sh
python -m research.validation.publication --output .build/accuracy-report
```

For a single edition add `--edition catalog` or `--edition brief`.
`NODE_DRIVER` can name an absolute path to the Playwright Node module.
`CHROME_DEV` can point to its compatible Chromium executable. The
two finished files are `NEC-Neo-antenna-accuracy.pdf` and
`NEC-Neo-brief.pdf`. Use the PDFs without `.raw` in their names.
Run on a clean revision to make the footer identify the exact inputs.

## Checks

* The [measurement audit](../reconstruction/check.py) first checks the
  source join. [The table policy](layout.py) ranks the visible errors
  between comparable predictions. It excludes omissions, bounds and
  absent results. Ties share bold. Only two or more comparable models
  can earn a rank.
* [The renderer](render.js) checks page geometry, overflowing labels,
  images and link targets before printing. [The PDF step](finish.py)
  adds numbered outlines and retains the document structure and links.
* [The independent audit](audit.py) reads the PDF back. It compares
  table text to the HTML, checks ranks, and recomputes 59 overview
  values for each edition. It checks the 34 cylinder rows, 36
  square-screen rows and 266 disk comparisons against the original
  readings and recorded solves. It also checks the outlines, link annotations,
  embedded fonts and page count. It checks external URLs against the
  source pages recorded in the HTML without contacting those sites.

Run `make check-reconstruction-evidence` for the saved numerical
controls and the [table tests](test_layout.py) without a browser.
The release wheel does not include the research data or renderer.
