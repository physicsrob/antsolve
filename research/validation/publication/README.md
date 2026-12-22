# Rebuild the antenna validation reports

Both editions start with the same overview of errors. The
**27-page catalog** covers 19 experiments. It gives the setup,
models and measurements for each one, then the full range and metal
tables, the coax comparison, both rod searches and definitions.
The **eight-page summary** uses the same measurements and selects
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
the earlier and current Antsolve values beside the same external
solver runs and measurements. The CSV contains 487 rows, including
repeated observations for alternative models. The report also draws
on the [sphere](../expanded/sphere-map.csv), [scattering](../expanded/cube.csv)
and [split specimen](../split/README.md) records.

`overview.csv` has one row for each quantity and solver, including
omissions and missing results. It retains the unrounded error, printed
error and rank. `sphere-patterns.csv` and `cube-scattering.csv` give
the angular observations. The [bundle guide](contents.md.in) describes
the same tables under their download names.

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
new Antsolve square. Use the square comparison for like ground shapes.
The blank power ratios in Antsolve's rows indicate that only the
absolute imbalance bound was retained, over three drive widths.

The same apparatus supports [two further comparisons](../resonance/README.md).
`rod-resonances.csv` gives the predicted resonance and the resistance
there. `rod-cuts.csv` gives the cut at the measured frequency. Each
has two direct search traces per rod and solver in `frequency-search.csv`
or `length-search.csv`. The [feed variants](../feedstudy/york.md)
in `rod-feeds.csv` describe a separate test on two rods. The
`box-comparisons.csv` file includes both the original voltage band and
an [explicit air line](../feedstudy/README.md) on the box.

The `disk-comparisons.csv` file pairs the [14 previously reserved
measurements](../monopole/results.md) with 19 predictions and controls
each. The 266 rows include signed impedance errors at three reference
planes. Filter by `variant=nominal` and the three named solvers to
recover the reflection table. The four [previously studied rods](../monopole/results.md#four-previously-measured-125-mm-rods)
use a separate impedance table. The two experiments share a laboratory.
Bold ranks the observed error even if the grid fails the independent
power check. The overview and experiment pages flag those failures.

For [coupled rods](../ladder/measurement.md), `parallel-rods.csv` gives
the magnitudes of both current modes. `rod-phasors.csv` retains the
real and imaginary parts of the original current on each leg.
`pickup-signals.csv` gives the [loop probe sensitivity](../ladder/pickup.md).
There are no measured current profiles for the separate
[insulated installation](../ladder/installation.md). The reports
keep that numerical comparison out of the empirical tables.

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
two finished files are `Antsolve-antenna-accuracy.pdf` and
`Antsolve-brief.pdf`. Use the PDFs without `.raw` in their names.
Run on a clean revision to make the footer identify the exact inputs.

When building both PDFs, the [packager](bundle.py) writes
`Antsolve-validation.zip` with the two audited PDFs, 16 CSV files,
the guide and `SHA256SUMS`. It verifies every file in the finished ZIP
against the exact bytes used to build it. The ZIP excludes raw prints,
unrelated files and browser diagnostics.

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
  table text to the HTML, checks ranks, and recomputes 74 overview
  values for each edition. It checks the 34 cylinder rows, 36
  square-screen rows, 266 disk comparisons, 64 box comparisons,
  current phasors and both sets of rod searches against the original
  readings and recorded solves. It also checks the outlines, link annotations,
  embedded fonts and page count. It checks external URLs against the
  source pages recorded in the HTML without contacting those sites.

Run `make check-reconstruction-evidence` for the saved numerical
controls and the [table tests](test_layout.py) without a browser.
The release wheel does not include the research data or renderer.
