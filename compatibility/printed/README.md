# Running the January 1981 NEC-2 listing

**Use this as the historical fixed-column reference on qualified cases.** We reconstructed the NEC and SOMNEC listings in Burke and Poggio’s [January 1981 Part II](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf). The GNU build runs all ten [Part III examples](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=105). All [26 selected checkpoints](evidence/comparisons.tsv) agree at the precision printed in the guide. The ground generator also reproduces [60 complex samples](../lineage/ground.tsv) to six significant digits. These checks assess compatibility. Independent physical validation is [separate work](../validation/README.md).

The [larger audit](../paper_tables/README.md) checks 990 printed rows from those same examples. The 26 initial checkpoints leave some differences undetected, including nine of 310 total gains. Use the [GM case](../changes/README.md) and [network witness](../lifetimes/README.md) when specifying the compatibility profile.

The source comes from the scan. We have no authenticated original tape or CDC binary. The [transcription review](review.md) records faint readings, an ambiguous branch label and the checks against later sources. The [host adaptation](host.py) preserves the original solver, capacities and file-backed matrix algorithms. It uses GNU arithmetic, record conventions and clocks. Preserve those qualifications when citing the results.

## Rebuild and check

The extraction needs Python with NumPy and SciPy, Poppler’s `pdfimages`, GNU Fortran and GNU `nm` for the storage audit. Use fresh output directories. This example reuses the compiler from the [native build](../fortran/README.md). The science interpreter can be the same Python used for the other checks.

```sh
.venv-scipy/bin/python -m compatibility.printed.build --fetch \
  --build .build/reference --output .build/printed --check
python3 -m compatibility.printed.replay --printed .build/printed \
  --output .build/printed-guide --check
python3 -m unittest tests.test_printed
```

Omit `--fetch` if `.build/acquisition/nec2prt2.pdf` is already present. Use `--pdf PATH` for a local copy. SHA-256 must match [the reviewed scan](build.json). For a standalone build replace `--build .build/reference` with `--noble` on the matching Ubuntu host, or `--fc gfortran` for a local GNU toolchain. The `--check` options require the recorded host results. Omit them for an exploratory run on another system. Each build writes its own manifest. The extraction can also run alone.

```sh
.venv-scipy/bin/python -m compatibility.printed.scan .build/acquisition/nec2prt2.pdf \
  --output .build/printed-source
```

The build stores `transcription/listing.txt` with both margins, right-trimmed `transcription/nec.f` and `transcription/somnec.f`, plus each hosted source, compiler log and executable. No scanned pages, transcripts, host Fortran files, binaries or original output listings are committed. Code here is for the audited research examples. Use a fresh working directory for each deck. These legacy binaries use fixed file units and assume valid array bounds. Do not expose them to arbitrary inputs.

For a quick manual replay, run the first four guide examples in a new directory. The original program reads **cards on stdin** and sends the listing to stdout.

```sh
root="$PWD"
work=$(mktemp -d)
(cd "$work" && "$root/.build/printed/nec" \
  < "$root/compatibility/lineage/printed/guide01-04.nec" > guide.out)
grep -A4 'ANTENNA INPUT PARAMETERS' "$work/guide.out"
```

For the complete set use [replay.py](replay.py). It keeps the raw inputs, listings, errors, exit statuses and side files with checksums. It also checks the end card, trailer, expected jobs, record lengths, matrix blocking and ground table. The [run fingerprints](evidence/runs.tsv) exclude only timing records. [File fingerprints](evidence/files.tsv) include all bytes. Use the [larger wire comparison](../historical/README.md) for a separate test against NEC2DX.

## Which executable produced which result?

| Build | Input and display | What it establishes |
| --- | --- | --- |
| `nec` and `somnec` | Original formats, blank-as-zero, one digit before the decimal in exponential output | 26/26 printed checkpoints and 60/60 ground samples |
| `nec-gnu` and `somnec-gnu` | Same numerical code, input editing and capacities. GNU default output scale | 9/26 printed checkpoints. Matrix files, saved Green’s function and ground grid are byte-identical to the primary pair |
| `nec-in-core` | Same as `nec` with 90,000 complex matrix entries in all four declarations | Diagnostic for differences due to the matrix storage path. Never substitutes for `nec` |

The output scale is consequential. For the unloaded dipole, the same E12.5 format yields `0.82698E+02` on GNU and `8.26979E+01` with the restored scale. [The guide, printed p. 99](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=107), gives 82.6979 Ω. `1P` applies only to exponential **output** and `0P` restores the scale before later fields. The transformer skips Hollerith text and numeric input formats. Exact numeric checkpoints leave differences in zero spelling, printer controls, spacing and timing outside that claim.

### Three useful controls

1. **Storage.** [Example 5](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=126) solves 78 wire equations in four blocks of 25 columns, with three used in the final block. Each of units 11–14 has four 31,200-byte payloads plus record markers. Example 6 solves 121 equations in eight blocks of 16, with nine used in the last. The segment capacity stays 300 and the matrix allocation stays 4,000 complex values.
2. **Input.** The [ambiguous sign](../lineage/README.md) in example 5 matters on this build too. The negative transmission-line impedance from the guide’s echo gives 42.3251 − j0.448449 Ω. The positive reading gives 95.4462 − j59.2937 Ω. We count only the echo-confirmed run. The [ten additional probes](evidence/probes.tsv) show that a trailing blank after 7 gives 70 segments. A trailing blank after the exponent in `1.E+1` gives 10¹⁰ V. A signed zero changes the geometry echo with the same current and impedance.
3. **Ground and saved matrices.** Example 10 runs SOMNEC from a 35-column `3E10.3,I5` record. Its 17,256-byte unit 21 has two four-byte length markers and a 17,248-byte payload. The last six values are eight-byte integers. Unit 20 has eleven records and embeds precisely that payload in record eight. The second job consumes the saved numerical Green’s function in the same working directory. Passing this case does not qualify unrelated saved-file formats.

The recorded GNU build issues 18 rank warnings in NEC at the calls between MAIN, NETWK, SOLGF and SOLVES. These involve legacy scalar and array arguments referring to the same storage. We retained the interfaces, documented the warnings in [build.json](build.json) and verified the shared-block sizes. The numerical tests exercise specific uses of those interfaces. They give no general guarantee about other compilers, optimizations or inputs.
