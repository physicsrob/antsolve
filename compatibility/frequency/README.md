# How much of the difference tracks wavelength?

**Changing one input frequency in a separate NEC2DX run made seven of nine printed port impedances coincide with the saved Torch values.** All nine original pairs differ. Every shifted run still differs in complex far field. None of the 18 altered inputs counts toward compatibility. No solver, canonical deck or saved comparison changed.

## Controlled comparison

Hold the Torch input and its archived listing fixed. Run the [pinned NEC2DX build](../fortran/README.md) three times per case. First use the exact original bytes. Then, in separate files, replace only the first real token of the single FR card, retaining 17 significant digits. In [results.tsv](results.tsv), each case has three trials.

| Trial | NEC2DX frequency | Interpretation |
| --- | --- | --- |
| `original` | f | Same input as Torch |
| `same_lambda` | f × 299800000 / 299795637.69272923 | Same nominal wavelength, +14.550936 ppm in frequency |
| `reverse` | f × 299795637.69272923 / 299800000 | Opposite shift in log frequency |

The ratio follows directly from the two implementations. In the [archived distribution](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2dx_src.zip), using the [host-adapted source](../fortran/build.json) at `sources/dx/nec2dx.f`, line 80 sets CVEL to 299.8. Lines 254–258 take FMHZ from TMP1. The first step uses that value without increment. Lines 578–600 form FR = FMHZ/CVEL and WLAM = CVEL/FMHZ and scale the geometry. The [Torch study](../../experiments/tensor/wire.py) uses C0 = 299795637.69272923 m/s and divides by frequency in Hz. The experiment uses the input tokens, even when rounded listing headers coincide. Neither the shift nor the choice of direction depends on the observed errors.

## Observations

Each number below is the magnitude of the complex difference between printed impedances in ohms. Zero means the printed real and imaginary parts agree. The two right columns compare jobs at different frequencies.

| Case | Original | Equal wavelength | Reverse |
| --- | ---: | ---: | ---: |
| [Half-wave dipole](../../benchmarks/models/half.nec) | 0.014492 | 0 | 0.028888 |
| [Short dipole](../../benchmarks/models/short.nec) | 0.040000 | 0 | 0.070000 |
| [One wavelength](../../benchmarks/models/length_100.nec) | 0.260768 | 0 | 0.512445 |
| [Parallel wires](../../benchmarks/models/parallel_lines.nec) | 0.012536 | 0 | 0.025082 |
| [Perfect ground](../../benchmarks/models/horizontal_g1.nec) | 0.024135 | 0 | 0.048276 |
| [Simple finite ground](../../benchmarks/models/horizontal_g0.nec) | 0.023821 | 0.000141 | 0.047623 |
| [Inverted V](../../benchmarks/models/inverted_v.nec) | 0.025016 | 0 | 0.049033 |
| [Three-element Yagi](../../benchmarks/models/yagi.nec) | 0.021483 | 0 | 0.042867 |
| [FUNET Yagi](../models/free/funet-yagi.nec) | 0.192797 | 0.002556 | 0.388474 |

The half-wave dipole's native reactance moves from +48.0086 to +48.0225 Ω under the equal-wavelength control and to +47.9948 Ω in reverse. The finite-ground case retains a 0.0001 Ω difference in each component. With conductivity present the complex dielectric term also depends on the factor multiplying conductivity and wavelength. Compare 59.96 at line 625 with ETA/K ≈ 59.95913 in the tensor study.

For each sampled direction, reconstruct both complex RP polarizations from the printed magnitude and phase. `RP_field_rel` is the Euclidean norm of the full difference divided by the corresponding native norm. Every sample is included at its original weight of one. No phase rotation, gain fitting or null mask is applied.

* In the 10 km FUNET Yagi case the native phase header goes from −81.17° to −119.61° at equal wavelength, exactly the Torch header. In reverse it goes to −42.73°. The respective relative field errors are 0.66559, 0.00013267 and 1.25720. The native range term is −360° times the fractional part of distance divided by wavelength (lines 7202–7206 and 7317–7322). The [candidate writer](../writer.py) uses the same convention.
* `RP_norm_ppm` measures one million times the Torch/native field norm ratio minus one million. For the seven printed impedance matches it remains +10.76 to +11.56 ppm. One hypothesis for later investigation is the explicit wire far-field prefactor. For the ordinary wire moment the native factor is 2 × 3.141592654 × 29.97922085 ≈ 188.365 (lines 3977–3980, 4034–4057 and 4125–4128). The candidate uses ETA/2 ≈ 188.367155, about 11.44 ppm higher. Rounded fields and currents prevent attributing the residual to a unique cause.

These are selected sensitivity probes. The reciprocal control increases both the impedance and field differences on all nine. The [original measurements](../evidence/study/comparison.csv) and [public cases](../evidence/public/comparison.csv) remain the evidence for same-input comparisons. Keep constants explicit in the compatibility profile. Never rescale user input to force agreement.

## Replay

Use the replay directory containing the paired `study/` and `public/` outputs. The saved tests need only Python. Regeneration uses the reference build, the paired raw reports and NumPy.

```sh
python3 -B -S -m unittest tests.test_frequency
.venv/bin/python -m compatibility.frequency.replay --build .build/reference \
  --paired .build/clean-replay --output .build/frequency --check
```

[Replay](replay.py) checks exact input and timing-independent listing hashes, drive and direction identity, and both original metrics before accepting the controls. Each native run creates its own deck, listing, logs, status and hash record below the new output directory. Each row carries both input and both listing hashes. Original Torch listings are read only. No new shared side files, ground tables or program installations are needed.
