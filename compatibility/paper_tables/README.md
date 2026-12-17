# How closely do the hosted programs match the paper tables?

The reconstructed [1981 listing](../printed/README.md) matches the guide on **every scored feed, wire current, wire charge and coupling field**. Of 310 total gains, 301 agree at printed precision and the other nine differ by 0.01 dB. The two fixed-reader ports tell us when the choice of reference matters.

| Program run on the six guide input files | Fields equal / compared | Total gains equal / compared | Changes in null classification | Largest finite total-gain difference |
| --- | ---: | ---: | ---: | ---: |
| 1981 reconstruction, GNU host | 10,407 / 11,038 | 301 / 310 | 0 | 0.01 dB |
| NEC2DX with restored fixed reader and BZ | 10,407 / 11,038 | 301 / 310 | 0 | 0.01 dB |
| NEC2D with restored fixed reader and BZ | 7,484 / 11,038 | 156 / 310 | 2 | 24.98 dB |

All six files have the same bytes in all three trials, including the [echo-confirmed TL sign](../lineage/README.md). See the [totals](evidence/totals.tsv), [breakdown by field](evidence/fields.tsv) and [every differing total gain](evidence/gains.tsv). NEC2D has [known problems on patches](../fortran/README.md#provenance-and-limits). In example 9 it twice gives the −999.99 null code at a direction with a printed gain of 7.86 dB. Subtracting those numbers would give a meaningless error. The largest ordinary difference there is at θ = 90°, φ = 170°, where NEC2D gives −17.40 dB against 7.58 dB.

## Scope of the check

[The observations](observations.tsv) cover 990 rows in 60 sections across all ten examples on 35 pages of Burke and Poggio's [January 1981 Part III](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=105). The 26 [initial checkpoints](../printed/evidence/comparisons.tsv) sample other quantities as well, including a normalized receiving result. The two studies overlap. Do not add their totals.

| Section | Rows | Unclear cells | Compared cells | Different from reconstructed build |
| --- | ---: | ---: | ---: | ---: |
| Antenna input | 13 | 0 | 143 | 0 |
| Wire current and location | 364 | 8 | 3,632 | 0 |
| Charge density | 7 | 0 | 70 | 0 |
| Patch current and location | 204 | 3 | 2,649 | 51 |
| Radiation pattern | 310 | 4 | 3,716 | 352 |
| Radiated field near ground | 10 | 0 | 90 | 1 |
| Near electric field | 48 | 2 | 430 | 113 |
| Near magnetic field | 33 | 0 | 297 | 114 |
| Coupling | 1 | 0 | 11 | 0 |

These counts include coordinates, repeated observations, tags, angles and 310 polarization sense cells. They have no weighting or interpretation as independent trials. This check omits geometry reports, power budgets, normalized and receiving summaries, timing, page controls, side files and other material outside the named tables. The reader checks section order within a job, table kind, row count, field widths and the patch number on the separate hosted record. A comparison uses exact decimal equality at the displayed digits, accepting differently written zeros. The example 2 source asterisk and sense codes retain their own meanings. No blanket phase wrapping, thresholding of small components or exclusion of nulls enters the counts.

### How to review the transcription

The scan SHA-256 is [pinned](../lineage/scan.py). Add eight to `page` to obtain the PDF page. `scan_y` is the approximate row center in pixels at the middle of the original 1,728 × 2,119 bilevel image, measured down from the top. Sections and rows start at one within the example and section respectively. [Field names and cut positions](__init__.py) specify the order. A blank sense is `_`, an uncertain observation is `?` and a solitary decimal point after a zero follows the printed form. The second pattern column pair can represent different polarization conventions. Keep its printed order.

The transcription used image-based character recognition on the scan. We deskewed the pages, fitted the pitch, separated fields at the printed decimal and exponent positions and classified digit shapes using samples from the guide. We reviewed low-confidence readings and disagreements against the original pixels, with the hosted output available during review. That review can introduce bias. Reserve separate examples for blind testing. The 17 uncertain readings include a missing sign on the wire position in [example 5](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=129), broken digits and obscured phases. They remain in place and contribute neither a match nor a discrepancy. The table preserves the adopted readings. The recognition experiments, source PDF and raster pages stay outside Git. To inspect the first gain discrepancy locally, use the scan obtained for [the public corpus](../models/README.md).

```sh
pdfimages -f 115 -l 115 -p .build/model-sources/original.pdf /tmp/partiii
awk -F '\t' '$1==3 && $2==3 && $4==3' compatibility/paper_tables/observations.tsv
```

The corresponding printed row is near y = 1624. A reviewer can inspect the other eight [gain positions](evidence/gains.tsv) the same way.

## Two experiments that separate causes

1. **Precision of the last digit.** A [separate diagnostic build](diagnose.py) changes just the total gain output from F8.2 to F18.11. Formatting the 310 values back to two decimal places recovers every original listing after excluding timings. In [example 3](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=115), θ = 20°, φ = 0°, the paper gives −4.21 dB and GNU prints −4.20 dB. The diagnostic value is −4.20483121330 dB. All [nine differing readings](evidence/rounding.tsv) are within 0.000311 dB of the midpoint between the two printed values. That establishes sensitivity to rounding. It cannot identify the historical unrounded values, machine arithmetic or conversion routine.
2. **Matrix storage.** The matching aggregate scores conceal [13 differing Eφ magnitudes](evidence/storage.tsv) between NEC2DX and the historical build. All come from example 6. Every absolute difference is 10⁻¹⁶ in the printed field units. Replaying the guide with only the reconstructed matrix capacity increased from 4,000 to 90,000 entries removes all 13. The two hosted programs then agree on the tokens in all 11,055 selected cells, including the 17 for which the ink was unclear. The [larger wire experiment](../historical/README.md) independently exercises both factorization paths.

**Keep phase and amplitude together.** Every one of the 185 differing radiation component magnitudes is below 10⁻⁹ in both printings. The 137 phase differences include weak components and also last-digit changes on substantial components. The three +90° versus −90° tilt differences in example 5 describe equivalent axes. Retain both the literal score and a separate interpretation of the observables. Neither the observed spread nor these examples set a production tolerance.

## Replay

Start with [the recorded builds and inputs](../reproduce.md). The first check only reads listings and requires standard Python. The second compiles the display control, runs it and the existing in-memory build in private directories, and compares their records. Use fresh output directories. Both commands take the paths produced by `compatibility.replay`.

```sh
study=.build/compatibility
python3 -B -S -m unittest tests.test_paper_tables
python3 -B -S -m compatibility.paper_tables.compare \
  --guide "$study/printed-guide" --lineage "$study/lineage" \
  --output .build/table-audit --check
python3 -B -S -m compatibility.paper_tables.diagnose \
  --printed "$study/printed" --build .build/reference \
  --guide "$study/printed-guide" --lineage "$study/lineage" \
  --output .build/table-controls --check
```

The first command with `--check` compares the field counts, gains and a digest over the scored output tokens. Its full per-cell differences go to `differences.tsv` in the output directory. A successful check reproduces the discrepancies in the committed evidence.
