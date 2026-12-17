# How the printed program was recovered

The primary evidence is the [443-page scan of UCID-18834, Part II](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf), SHA-256 `c4c631b86ee6b4f1d4b8d6add4687a515ead0551a6e17b196b78d3361c0dd403`. The [page map](pages.tsv) identifies 182 pages containing 8,668 numbered source cards. The first 8,005 cover 73 NEC program units. The remaining 663 cover eight SOMNEC units. Row numbers below are one-based in that combined sequence. A paper page is ten less than its PDF index. Source labels can repeat across routines.

## Extraction and proofing

[scan.py](scan.py) obtains the original monochrome pixels with `pdfimages`. For each page it finds the two columns of line numbers independently. Their units digits are 80 character positions apart. The grid follows the local pitch and skew of the print. It samples each cell as a 23 × 15 bitmap, then binomial smoothing and decimation produce 96 features per active cell. The [calibration points](font.tsv) identify 2,248 reviewed positions on the same scan, including damaged examples and marks on blank paper. Each record’s `cell` counts from the left of the 85-character row. Source columns 1–72 occupy cells 7–78. An underscore denotes a space.

We initially read selected lines, trained small exploratory glyph classifiers, aligned the results with later ports and checked disagreements against the page images. For reproduction we reduced the reviewed readings to calibration points and [44 remaining corrections](corrections.tsv). The extraction fits kernel ridge regression to those points, using the fourth power of cosine similarity, a diagonal penalty of 0.01 and one response per glyph. The known calibration readings take precedence. Each remaining correction checks the expected initial reading before substitution. Margins include a few reconstructed digits where the print has dropped out. The verifier checks both numbers, the routine tag, every page hash, the complete transcription and both right-trimmed sources.

This is a reproducible reading of one scan. The corrections and calibration are part of the transcription. Their counts are **not** an independent character-accuracy estimate. No learned binary, external OCR engine or later Fortran source is needed at replay.

### Independent review

A separate reviewer reassembled 6,819 noncomment NEC statements, preserving statement labels. They aligned statement sequences by routine against the [Linux, NEC2D, NEC2DX and Sun-4 descendants](../fortran/README.md#provenance-and-limits) from [FUNET](https://www.nic.funet.fi/pub/ham/antenna/NEC/). A match means that at least one later source has an aligned counterpart. Normalization covered precision suffixes, type-specific intrinsics, corresponding capacities and PRINT versus WRITE. These counts guided visual review. Shared ancestry limits their evidentiary value.

| NEC statements | Match after reassembly and removal of spaces | Match after further normalization | No aligned match |
| --- | ---: | ---: | ---: |
| Code, including END and conditional output | 5,721 | 72 | 81 |
| DATA | 20 | 28 | 7 |
| Declarations | 251 | 73 | 33 |
| Nonconditional I/O | 112 | 169 | 11 |
| Unit headers | 69 | 2 | 2 |
| FORMAT | 131 | 0 | 37 |

The reviewer examined every unaligned executable statement, all 55 DATA statements, 16 faint arithmetic signs and 24 blank sites with residual ink outside comments and formats. All 32 occurrences of the DATA common block and all 15 occurrences of DATAJ have consistent declarations within their respective blocks. A check of 1,589 numeric references found the QDSRC ambiguity below. Separate reviews checked the long formats in MAIN, DATAGN, NETWK, LOAD, PRNT and RDPAT and covered SOMNEC’s 47,736 card positions. The latter included visual review of 172 disagreements with a second glyph recognizer. Human judgments cannot be replayed by the checksum verifier.

## Readings that matter

| Row and scan | Reading retained in the transcription |
| --- | --- |
| [1672, CMWS](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=75) | A stray mark below and left of the expected comma position ends a declaration. There is no continuation and the later declarations end at EZC. We read the cell as blank. |
| [2463, DATAGN](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=98) | The wire radius cutoff reads `1.E-101`. Later ports compare with zero. |
| [3936, GFIL](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=167) | The tail of Q is unclear. Subsequent references and three later sources support `NEQ`. |
| [4512, HINTG](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=202) | Two ink remnants, the neighboring sign changes and all four later versions support a minus sign in column 11. |
| [6459, QDSRC](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=294) | The label resembles 6. Retain 6 in the raw transcription. This duplicates 6456, leaves two branches to 8 unresolved and makes the branch to 6 ambiguous. The host uses 8 at 6459, as in all four descendants. |
| [7814, TRIO](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=352) | The diagnostic spells `CONNENTION`. The spelling is preserved. |
| [8020, SOMNEC](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=404) | The second angular increment reads `.0872664626`. The archived single-precision port prints `.0872654626` in its source. The double-precision source agrees with the scan. |
| [8658, SAOA](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=436) | A blot obscures the second character of `B0P`. The declaration, earlier use and both SOMNEC descendants support zero. |

## GNU host edits

[host.py](host.py) checks the transcription hashes before introducing these changes. The [manifest](build.json) pins every resulting source and binary. Record the selected build along with any reference result.

- Remove machine-specific PROGRAM file lists. Unit 5 reads standard input, PRINT writes standard output and file units remain local to the run. Reopen unit 5 for blank-as-zero editing, following [Part III, p. 14](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=22). Replace the [site-dependent clock](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=324) with CPU_TIME. SOMNEC shares TEST from [p. 340](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=350), as indicated on [p. 427](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=437).
- Supply the implicit entry arguments for [BLCKIN](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=43) and [DB20](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=100). Use standard sequential READ with the existing end-of-file branch in place of [CDC ENF](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=115). Resolve the QDSRC label as above.
- [PRNT](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=290) expects ten characters per word. Pass the [six loading labels](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=235) as padded character data. Retain the original word count and output width. Apply the [display scale](README.md#which-executable-produced-which-result) only in the selected profiles.
- Use eight-byte default INTEGER, REAL and DOUBLE PRECISION. The [tangent and connectivity arrays](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=24) share storage. A small compiler probe showed that promoting only REAL made a write to the second tangent element overwrite integer slots three and four. Equal widths preserved the intended indexing. Several legacy arrays are dimensioned as one element and rely on larger associated storage. The [recorded flags and byte sizes](build.json) describe this specific GNU build.
- In the diagnostic capacity build only, change the matrix size in rows 26, 68, 3879 and 4170. The [original 4,000-entry path](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=25) remains the historical control.

The [main frequency loop](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=31) updates the frequency cumulatively and rescales existing geometry. Patch area scales with the ratio squared. Preserve that evaluation order when a compatibility claim requires original rounding. [NETWK](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=262) has a 30 × 30 matrix and a ten-element voltage-source buffer. Both capacities matter.
