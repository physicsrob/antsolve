# Twelve NEC-2 examples in January 1981 fixed columns

Start with `decks/half.nec`. A center-fed, 21-segment dipole spans 0.5 m in free space. Its wire radius is 1 mm. At 299.792458 MHz the reference prints **84.8163 + j48.0086 Ω** and a peak of **2.18 dBi**. Keep the original card bytes, including leading blanks and decimal points. The report rounds the frequency to 299.79 MHz.

These are three-column geometry tags with blank-as-zero numeric input. Use the reader for the historical layout. Running these files through a whitespace parser or a four-column geometry reader can change the antenna.

## Check another backend

Unzip the archive in a new folder. Run each `decks/NAME.nec` once and save `NAME.out` in a separate report directory. Keep each sweep together. The checker uses Python 3.10+ with the standard library. It never executes a solver.

```sh
sha256sum -c SHA256SUMS
python3 check.py /path/to/reports half loaded
python3 check.py /path/to/reports
```

To run the pinned GNU reconstruction on a Unix host, set absolute paths to its two local executables. Start in the unzipped folder. Isolate jobs because the original program uses fixed Fortran unit numbers. Only `horizontal_g2` requires a separate Sommerfeld table. The supplied `somnec.in` specifies relative permittivity 13, conductivity 0.005 S/m and 7.15 MHz. A solver with its own grid generation can use the corresponding deck directly.

```sh
set -eu
kit="$PWD"
NEC=/absolute/path/to/nec
SOMNEC=/absolute/path/to/somnec
reports="$(mktemp -d)"
for deck in "$kit"/decks/*.nec; do
  name="$(basename "$deck" .nec)"
  mkdir "$reports/$name"
  (
    cd "$reports/$name"
    if [ "$name" = horizontal_g2 ]; then
      "$SOMNEC" < "$kit/somnec.in" > somnec.log
      test -s fort.21
    fi
    "$NEC" < "$deck" > "$reports/$name.out"
  )
done
python3 check.py "$reports"
```

## Read the results

| Cases | What to check |
| --- | --- |
| `half`, `loaded` | A 12 Ω and 5 nH center load raises the printed impedance to 96.8163 + j57.4269 Ω. |
| `folded`, `phased` | Four wires form the folded dipole. The phased pair has two drive segments, 11 and 32. |
| `monopole`, `inverted_v` | The monopole touches perfect ground. The inverted V has two arms above ground. |
| `horizontal_g1`, `horizontal_g0`, `horizontal_g2` | A 20 m dipole 4 m above ground has resistances 18.7237, 41.9618 and 49.771 Ω for perfect, reflection-coefficient and Sommerfeld–Norton ground respectively. |
| `fr_rp`, `fr_xq_rp`, `fr_xq_fr_rp` | The first job prints three patterns. In the second, the pattern follows the sweep and uses the final frequency only. Repeating FR in the third gives three patterns again. |

`expected.csv` records the ordered frequency headings, every printed complex feed impedance, pattern sizes and selected total gains at the zenith, along +x and at the sampled peak. The checker requires the 120-column feed and pattern rows shared by these GNU NEC-2 builds, the specified angle order, an EN echo and a runtime trailer. `-999.99` is the printed floor. Exit 0 means every selected event and value matched. Exit 1 reports a missing file or discrepancy. This small selection cannot establish complete compatibility or physical accuracy.

## Reference

These values were regenerated from a GNU Fortran reconstruction of the [January 1981 Part II listing](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf). We have no authenticated CDC executable. The same selected results were independently obtained using free-field inputs on NEC2DX. The archive contains generic decks, a ground-generator input, the checker and measurements. `reference.json` records scan, source, compiler, binary, grid and untimed listing hashes. No historical code or solver is included.

In the Antsolve repository, verify the archive offline with `python3 -B -S -m compatibility.smoke.fixed`. Add `--printed .build/printed` to regenerate the table from the pinned executables and compare it to the packaged observations.
