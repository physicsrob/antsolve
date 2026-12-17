# Which impedance does the card set?

**Treat `ZO` and `Z0` as dialect extensions.** In an ordinary NEC-2 deck a reference for the sweep table belongs to the `EX` card. A transmission line's characteristic impedance belongs to `TL`. Changing a report reference and changing the actual line have different consequences.

## Historical controls

The [four decks](__init__.py) use a seven-segment dipole with a one-volt feed and 250 and 251 MHz samples. Both the [1981 reconstruction](../printed/README.md) and [fixed-column NEC2DX](../lineage/README.md) accept the plain control. Setting the low digit of EX I4 to 1 and EX F3 to 75 adds an impedance table normalized to 75 Ω. Both runs give the same printed feed impedances, 50.4108 − j116.965 Ω and 50.9330 − j113.502 Ω. See [MA298–301](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=28) and the separate [network controls](../lifetimes/README.md).

Inserting either `ZO 75` (letter O) or `Z0 75` (digit zero) after `GE` produces an invalid control-label diagnostic, no feed rows and no completion trailer, with process status zero on both builds. The [candidate tests](../../tests/test_impedance.py) check separate refusals of these labels and normalized EX. It accepts the plain control. [Native results](results.tsv) include input and timing-free listing hashes.

## Source comparison for later dialects

The [Ubuntu 4.4.12 package](https://packages.ubuntu.com/noble/xnec2c) corresponds to the [reserved collection](../models/README.md). Its upstream source and [4.4.17](https://packages.ubuntu.com/source/resolute/xnec2c) both list only `ZO` in the 20-command table in `src/input.h`. `Read_Commands` compares two characters and copies the first integer to the measurement reference. It defaults to 50 Ω. The [source audit](sources.tsv) records one-based locations for the table, comparison, dispatch and assignment in `src/input.c`, the default in `src/main.c` and the reflection coefficient in `src/measurements.c`. In 4.4.12, lines 797 and 1182 of `input.c` assign separate fields for EX and TL. The [version 5.0 manual and release notes](https://www.xnec2c.org/) name `Z0` as the canonical spelling and explicitly support the earlier `ZO`. Preserve original bytes and record version and dialect in future evaluations.

This is a static finding for the 4.x sources and a documentation finding for 5.0. No xnec2c engine, evaluation deck or associated CSV was used for these controls.

## Replay

Use a new working directory for each run. The source check is optional and reads four named files from each archive after checking SHA-256.

```sh
mkdir -p .build/xnec-sources
for v in 4.4.12 4.4.17
do
  f="xnec2c_${v}.orig.tar.xz"
  curl --fail --location "https://archive.ubuntu.com/ubuntu/pool/universe/x/xnec2c/$f" \
    --output ".build/xnec-sources/$f"
done
python3 -B -S -m compatibility.impedance.replay --printed .build/printed \
  --control .build/compatibility/lineage/build/nec2dx-bz/nec2dx-bz \
  --sources .build/xnec-sources --output .build/impedance --check
.venv/bin/python -m unittest tests.test_impedance
```
