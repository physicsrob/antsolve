# Rebuild the antenna validation reports

Both editions start with the same overview of errors. The
**20-page catalog** gives each of the 16 experiments its own page,
followed by the ranges, cylinder and box readings and definitions.
The **six-page summary** uses the same measurements and selects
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
  table text to the HTML, checks ranks, and recomputes 50 overview
  values for each edition. It checks the outlines, link annotations,
  embedded fonts and page count. It checks external URLs against the
  source pages recorded in the HTML without contacting those sites.

Run `make check-reconstruction-evidence` for the saved numerical
controls and the [table tests](test_layout.py) without a browser.
The release wheel does not include the research data or renderer.
