# Reproduce the comparisons

Use the full research checkout. Nothing here changes the production
solver. The [selection notes](plan.md) record which results were already
known before the new runs.

## Offline checks

From the repository root, Python 3.10 or later is enough to regenerate
the comparisons in memory, compare them with the saved CSVs and
check the plotted coordinates. No compiler, network, solver or PDF
is required.

```sh
python3 -S -m research.validation.check
```

The short report is `python3 -S -m research.validation.expanded.report`.
It checks the number and type of samples, wire controls, sparse versus
dense crossings, missing crossings, invalid passive results, clipped
scattering nulls, field normalization and numerical sensitivity. The
[figures](figures.py) use fixed SVG coordinates. Adding `--write` to
the `expanded.report` and `expanded.figures` commands replaces the
joined CSVs and the eight guide plots from the saved evidence. Neither
command calls a solver.

## Executables

For fresh predictions install the project's research dependencies and
use the [Fortran build](../../../compatibility/fortran/README.md#reproduce-the-experiment)
that matches [build.json](../../../compatibility/fortran/build.json).
The runners verify both `nec2dx` and `somnec2d`. The reference is a
compiled double-precision NEC-2 distribution. The earlier [two-solver
study](../paired/README.md#reproduce-the-comparison) gives the rest of
the Fortran and Antsolve wire runs.

We built [OpenNEC 2.5.1 at 8ae388e](https://github.com/maurymarkowitz/OpenNEC/tree/8ae388e305db7d1b1e2d0f4075e449e022793405)
unmodified with GCC and the original matrix backend. The `-f original`
argument chooses the listing format. The binary SHA-256 here was
`d1674745591815954b94f747f94f6aa37604212d904805846a638bb101bf4567`.
A different path or compiler can change the binary. The source archive
digest identifies the input to the build.

```sh
set -eu
ref="$PWD/.build/reference"
out=$(mktemp -d)
rev=8ae388e305db7d1b1e2d0f4075e449e022793405
curl -fsSL "https://codeload.github.com/maurymarkowitz/OpenNEC/tar.gz/$rev" -o "$out/onec.tgz"
printf '%s  %s\n' ff097628de455f8ead5b99fb72cb5ec0affbbe9410c925bf21522d6ad70a0771 "$out/onec.tgz" | sha256sum -c -
tar -xzf "$out/onec.tgz" -C "$out"
make -C "$out/OpenNEC-$rev" BACKEND=original CC=gcc
onec="$out/OpenNEC-$rev/onec"
"$onec" -v
```

## Fresh calculations

Keep the variables from the previous block. All output goes to the
new temporary directory. The OpenNEC runs start a process in a private
directory for each generated deck. `scan` evaluates 12,036 receiver
placements. Use `--smoke` with `replay` or `cylinder` for a first test.
The wire and patch jobs only process their own bounded geometries.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
p=research.validation.expanded
for family in rods pipes
do
  python3 -m "$p.$family" --native "$ref" "$onec" > "$out/$family-native.csv"
  python3 -m "$p.$family" > "$out/$family-default.csv"
done
for family in curve loops
do
  python3 -m "$p.$family" --native "$ref" "$onec" > "$out/$family.csv"
done
for mesh in standard fine edge
do
  python3 -m "$p.routed" "$mesh" > "$out/routed-$mesh.csv"
done
python3 -m "$p.cylinder" "$ref" > "$out/cylinder.csv"
python3 -m "$p.cylinder" "$ref" --onec "$onec" > "$out/onec-cylinder.csv"
for study in yagi hertel media feeder box scan
do
  python3 -m "$p.replay" "$ref" "$onec" "$study" > "$out/onec-$study.csv"
done
for study in yagi hertel
do
  python3 -m "$p.replay" "$ref" "$onec" "$study" --ek > "$out/ek-$study.csv"
done
python3 -m "$p.replay" "$ref" "$onec" widths > "$out/beam.csv"
python3 -m "$p.polyethylene" > "$out/polyethylene.csv"
python3 -m "$p.sphere" --native "$ref" "$onec" > "$out/sphere-native.csv"
python3 -m "$p.sphere" --curves "$ref" "$onec" > "$out/sphere-curves.csv"
for f in 8700 9740
do
  python3 -m "$p.sphere" --mhz "$f" > "$out/sphere-$f.csv"
  python3 -m "$p.sphere" --mhz "$f" --gaps > "$out/gaps-$f.csv"
done
python3 -m "$p.sphere" --refine > "$out/sphere-high.csv"
```

* [Rods](rods.py) produces dipole admittance in mS, Belgrade monopole
  admittance in mS and equivalent York impedance in Ω. For Ohio State
  the same axial calls already exist at the [individual markers](../../../experiments/lab/eight/README.md).
  [The curve](curve.py) is a separate sweep of the plotted band.
  [Routed wires](routed.py) repeat the eligible markers on the
  [general jacket model](materials.md#the-general-jacket-model).
* [Loops](loops.py) pairs the jacketed square and uncoated wire controls
  with the two different [material experiments](materials.md). The
  existing [strip calculations](../loop/README.md) are reused.
* [Pipes](pipes.py) retains the raw reactance scans and [the second
  representation](cylinder.py) retains the patch counts. See the
  [reading instructions](metal.md#reproduce-the-trace-readings).
* [Replay](replay.py) shares the earlier deck generators, receiver
  current extraction and pattern conventions. Fortran and OpenNEC
  currents have the precision of the listings. The original NBS
  comparison checked forward and rear gain against unrounded results.
  The new beamwidth rows use the native printed gain cuts.
* [Polyethylene](polyethylene.py) calls the installed operators directly.
  A 4 × 4 mesh is available via `--smoke`. Compare the level, mesh
  dimensions, units and printed precision before interpreting small
  numerical differences in any fresh result.
* [Dipole and sphere](sphere.py) uses the public surface solver. The
  [point source](mie.py) in the scale check below is an independent
  calculation using NumPy and SciPy. No solver uses measured samples
  to set the material or dimensions.

## Calculations read from the literature

The [PDF manifest](../documents.csv) records exact source editions.
The [NEC-5 validation manual](manual.py) is a separate, locally supplied
file. Read the predicted curves on PDF page 35 of the edition with
SHA-256 `5b4b63925fbc17c1d4314e9f5775a6b42cc0a5452f378b114e6887ad676710a0`.
The [published cube figures](https://www.fresnel.fr/perso/chaumet/articlepdf/Eyraud_RS_08.pdf#page=6)
are on PDF pages 6 and 7. Both readers use `pdftocairo` and the
calibrated SVG coordinates, tested with Poppler 24.02.0. Set `manual`
and `eyraud` to the corresponding local PDF paths.

```sh
python3 -S -m "$p.manual" "$manual" > "$out/manual.csv"
python3 -S -m "$p.scattering" "$eyraud" > "$out/eyraud.csv"
```

For the [dipole and sphere](sphere.md), set `rolly` to the published
PDF and `preprint` to the authors' copy listed in the manifest. The
published vector traces preserve the two measured sweeps separately.
The preprint has a lossless color image. Poppler supplies `pdfimages`
and `pdftocairo`. Use an interpreter with SciPy for the third command.

```sh
python3 -S -m "$p.polar" --published "$rolly" > "$out/polar.csv"
python3 -S -m "$p.polar" --preprint "$preprint" > "$out/map.csv"
python3 -m "$p.mie" > "$out/mie.csv"
```

The PDFs are unnecessary to inspect the saved comparisons. The original
[box readings](../../../compatibility/validation/evidence/box.csv),
[NEC-4.2 readings](../../../experiments/lab/independent/landmarks.csv)
and [loop marker locations](../loop/markers.csv) are also preserved.
