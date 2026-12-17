# Which NEC-81 reproduces the Delaware height sweep?

**The author's Python conversion reproduces all 42 displayed NEC-81 values.** The
[public table](https://udel.edu/~mm/nec5/dipoleHgtSweep.html) reports R and X to
0.1 Ω and total zenith gain to 0.01 dBi for seven heights and two ground models.
The [November 21 source](https://github.com/ab3ap/nec81/commit/fd3e4865cc0cb15da920fac70f910ee2f014f61f)
and the [December wheel](https://udel.edu/~mm/nec81/) each match at that precision.
The table omits the exact executable and raw reports. The evidence identifies a
reproducible implementation family, with the original publication run still unverified.
Keep the native [NEC2DX and Sun-4 comparisons](../fortran/README.md) separate.
This comparison says nothing about which implementation is more physically accurate.

## Same input bytes

We used the author's [deck generator, report reader and height convention](https://github.com/ab3ap/nec81/blob/fd3e4865cc0cb15da920fac70f910ee2f014f61f/nec81/somnec/tests/sweepGn0Gn2.py#L13-L23)
(lines 13–23, 85–128 and 149–176). The center-fed 20 m dipole has 21 segments
and radius 1 mm at 7.15 MHz over εr = 13 and σ = 0.005 S/m. Heights use
299.792458 / 7.15 metres per wavelength rounded to four decimal metres **after**
multiplication. The first of 19 directions at φ = 0° is zenith. These decks
differ in height serialization and sampling from the [earlier reconstruction](../../benchmarks/heights/free/).
Each new deck went unchanged to both Python ports and native NEC2DX. Only three
`GN 2` rows disagree with the page in NEC2DX.

| Height | November Python report, Ω | NEC2DX report, Ω | Zenith dBi, Python / NEC2DX |
| --- | ---: | ---: | ---: |
| 0.02 λ | 72.377 − j9.19207 | 77.5443 + j9.79033 | −4.24 / −4.48 |
| 0.05 λ | 52.7458 − j19.1299 | 54.4521 − j17.5746 | 0.46 / 0.33 |
| 0.50 λ | 69.0147 − j43.4086 | 62.4791 − j41.1156 | −6.27 / −5.83 |

The [results](results.tsv) give each deck's SHA-256 and triples of R, X and zenith dBi.
`november` and `nec2dx` retain only the precision printed by each program.
`wheel` uses the December API with automatic SOMNEC. `wheel_sun4` supplies the
[Sun-4 pilot's](../fortran/results.tsv) single-precision `fort.21`, identical across
all seven heights. The largest change in the wheel's complex impedance was
0.00273 Ω. All 21 displayed `GN 2` values survived the substitution.
This rules out grid generation alone as an explanation for the large differences.

## Two source differences worth preserving in the record

The [probe](./_probe.py) counted calls on return in the unchanged November code.
The counts describe the Python execution. The native source serves as a comparison.

* **Low heights.** The [1981 INTRP listing, IT33 and IT49](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=216)
  checks the second radial origin when choosing a new grid after testing for
  stencil reuse. The [Python selector](https://github.com/ab3ap/nec81/blob/fd3e4865cc0cb15da920fac70f910ee2f014f61f/nec81/intrp.py#L26-L45)
  checks the first. The [origins](https://github.com/ab3ap/nec81/blob/fd3e4865cc0cb15da920fac70f910ee2f014f61f/nec81/somnec/somnec.py#L28)
  are 0, 0.2 and 0.2 λ. At 0.02, 0.05 and 0.10 λ, respectively 2,953, 1,199
  and 21 interpolation calls had radius ≤ 0.2 λ. None used grid 1. Radii
  below 0.2 λ therefore require extrapolation in this port.
* **Half a wavelength.** The [squared separation test](https://github.com/ab3ap/nec81/blob/fd3e4865cc0cb15da920fac70f910ee2f014f61f/nec81/nfpat.py#L321-L339)
  routed all 441 pairs to GWAVE, with zero interpolation calls. In the X6
  contribution to ERH the [Python code](https://github.com/ab3ap/nec81/blob/fd3e4865cc0cb15da920fac70f910ee2f014f61f/nec81/main2.py#L68-L81)
  uses the squared vertical direction cosine. The [1981 listing, GW63](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=191)
  uses its complement. The archived Sun-4 files agree with the printed
  listing at `intrp.f` lines 40 and 56 and `main2.f` line 73.

These are candidate explanations. Isolating each contribution would require a
separate experiment. This replay leaves solvers, constants and compatibility
gates unchanged and excludes NEC-5.

## Reproduction

The archived evidence can be tested offline with the Python standard library.

```sh
python3 -S -B -m unittest tests.test_ground_reference
```

### Optional network acquisition

Run from the repository root. Keep these external files in an ignored cache.
The November archive has two package trees. Use the top-level `nec81/` package,
which contains the sweep script and SOMNEC support.

```sh
cache=.build/ground-sources
commit=fd3e4865cc0cb15da920fac70f910ee2f014f61f
mkdir -p "$cache/nov"
curl --fail --location "https://codeload.github.com/ab3ap/nec81/tar.gz/$commit" \
  --output "$cache/nov.tar.gz"
tar -xzf "$cache/nov.tar.gz" -C "$cache/nov" --strip-components=1 "nec81-$commit/nec81"
curl --fail --location https://udel.edu/~mm/nec5/dipoleHgtSweep.html \
  --output "$cache/dipoleHgtSweep.html"
curl --fail --location https://udel.edu/~mm/nec81/nec81-2.2.0-py3-none-any.whl \
  --output "$cache/nec81-2.2.0-py3-none-any.whl"
```

### Optional offline replay

[Replay](replay.py) pins the page, wheel, Sun-4 grid and a digest of the 35 Python
files in the November package before starting any third-party code. The tree
digest hashes each sorted relative path, a zero byte and its binary SHA-256.
The December wheel runs directly from the cache without installation. Each
Python invocation gets its own interpreter, a local home directory and one
BLAS thread. The November invocation uses the upstream CLI entry point with
plotting off and a blank line for automatic grid generation.

Use the [Fortran build and pilot](../fortran/README.md) and a fresh output
directory. The recorded run used CPython 3.13.12, NumPy 2.5.0 and SciPy 1.18.0.
`--check` compares the complete TSV byte for byte on this host. Raw inputs,
reports, logs and extracted records stay under the output directory.

```sh
python -m compatibility.ground_reference.replay \
  --cache .build/ground-sources --build .build/reference \
  --pilot .build/fortran-pilot --output .build/ground-replay --check
```
