# Do the optimizer's decisions survive remeshing?

**For the first move and the selected design, yes in all twelve comparisons. For fine adjustments, the answer depends on the mesh.** We would keep differentiable physical layouts and fixed cuts during a search. Compare each finalist with the original antenna on several common meshes before accepting a small improvement. The [source and power checks](balance.md) give a separate reason to be cautious about absolute gain.

The installed [`antsolve.design`](../../docs/design.md) implementation reproduced the nine archived CSVs in the original environment. A [separate study](../meshing/README.md) now holds geometry fixed and tests the choice of mesh.

## What changed

The [protocol](protocol.md) fixed three example antennas, objectives, bounds and 30 updates per search. All used the existing CPU PyTorch NEC-2 kernel. We saved the start and all 30 steps of each search in the [training archive](evidence/training.csv) at commit `099c63a` before trying other meshes. The selected point is the earliest best score seen, with no claim of a global optimum.

| Task | Selected geometry | Training result | Results on four other meshes |
|---|---|---|---|
| Dipole in free space | Step 27, 47.241 cm tip to tip, down from 50 cm | Reflected power fraction into 50 Ω fell from 17.17% to 3.18% | Down 14.51–15.89 percentage points. Selected fraction 3.18–5.25% |
| Three-element Yagi in free space | Step 25, reflector 49.0 cm, director 46.466 cm, equal spacing 19.656 cm | +1.136 dB along +x | +1.085 to +1.106 dB |
| Routed doublet over GN 0 soil | Step 13, both guides moved from x = 3 to x = 1 m. Arms stayed at 10 m | +2.05% mean linear gain at 60° azimuth and 15° elevation | +1.68% to +1.74%, about +0.07 dB |

The Yagi reflector reached its lower bound. The doublet started with its arms at the upper bound. Their derivatives favored still longer arms. The guide hit its lower bound and steps 14–30 repeated the same design. Each line conductor shortened from 14 to 13.343 m. Moving the guides changed both the bend angles and the length of line. This experiment cannot isolate either effect.

## What survived each comparison

The [independent construction](rebuild.py) rebuilt the geometry at all 93 recorded steps in a different span order. It used the same numerical kernel, with a separate scalar solve for each frequency. Its original-mesh scores agreed with the training scores within 1.3 × 10⁻⁹ in absolute value. The [775 frequency rows](evidence/transfer.csv) cover 465 design and mesh combinations. Repeated points remain in the record.

The original meshes had 21, 63 and 49 segments respectively. Each comparison multiplied ordinary counts by two or four. An intact drive uses one span. A split drive distributes the same 1 V over that same extent in two or four equal parts. The 4× meshes stress short segments. No finest mesh serves as ground truth.

| Comparison mesh | Dipole best step | Dipole reversals / 30 | Yagi best step | Yagi reversals / 30 | Doublet best step | Doublet reversals / 13 |
|---|---:|---:|---:|---:|---:|---:|
| 2× intact | 28 | 2 | 26 | 3 | 13 | 0 |
| 4× intact | 15 | 2 | 27 | 6 | 13 | 0 |
| 2× split | 28 | 2 | 26 | 3 | 13 | 0 |
| 4× split | 28 | 2 | 27 | 6 | 13 | 0 |

A reversal means the same move from step *i* − 1 to *i* increased the score on one mesh and decreased it on the other. This exploratory count excludes tied moves under the protocol's direction rule. The [summary](evidence/summary.csv) lists the exact steps. There were 26 reversals in 292 comparisons with a direction, all on the dipole or Yagi. For example, moving the Yagi from step 25 to 26 cost 0.00406 in linear gain on the training mesh and gained 0.01739 on the 4× split mesh.

All eight dipole and Yagi comparisons preferred another step along the same path. The greatest advantage over the selected design was only 0.0665 percentage points of reflected power for the dipole and 0.0097 dB for the Yagi. The same initial move and overall improvement were much less sensitive than their precise stopping points.

## What the band sweep adds

The doublet objective averaged **linear** gain at 7.1, 14.2 and 28.4 MHz with equal weights. It excluded matching, tuner losses and coverage in other directions. The [follow-up sweep](evidence/station.csv) compares only the original and selected layouts at 63 frequencies. For each mesh the same cuts serve both layouts. No sweep result fed back into selection.

| Window | Samples improved on each mesh | Range of changes across all samples and meshes | Change in band mean on 4× intact |
|---|---:|---:|---:|
| 7.0–7.3 MHz | 13 / 13 | +0.050 to +0.163 dB | +0.065 dB |
| 14.0–14.35 MHz | 0 / 15 | −0.413 to −0.192 dB | −0.331 dB |
| 28.0–29.7 MHz | 35 / 35 | +0.285 to +0.382 dB | +0.347 dB |

Taking the mean of the [three band means](evidence/bands.csv) gives +0.067 to +0.087 dB across the five meshes. Each dB change is the logarithm of a ratio of linear means. The 35 samples in the upper band carry the same combined weight as the 13 in the lowest band. These windows include the three training frequencies. This is a check of how the tradeoff extends across frequency.

The [station example](README.md#what-will-the-tuner-see) uses the 4× intact cuts. These are its terminal impedances and sampled peaks at azimuth 90°, away from the optimization direction.

| MHz | Start Z (Ω) | Selected Z (Ω) | Start peak | Selected peak |
|---|---:|---:|---:|---:|
| 7.1 | 408.52 − j1177.84 | 636.50 − j1407.15 | 6.05 dBi at 39° | 6.09 dBi at 40° |
| 14.2 | 82.50 − j315.37 | 108.07 − j475.19 | 8.87 dBi at 20° | 8.87 dBi at 20° |
| 28.4 | 122.83 + j258.21 | 103.43 + j28.94 | −13.76 dBi at 11° | −19.45 dBi at 30° |

On that last row the 60° cut peak rose from 8.75 to 8.95 dBi at 10°. Moving the guide can improve one direction while deepening a weak cut. On the original mesh the selected 7.1 MHz impedance is 496.14 − j1379.38 Ω. The selected three-frequency mean ranges from 2.517 to 3.132 across meshes, much wider than any paired increase (0.0415–0.0629). These are consequential differences for a station decision.

## What the checks establish

* **Differentiation.** At both endpoints each coordinate's derivative kept its sign across meshes. The gradient dotted with the actual first displacement predicted an improvement on all 15 task and mesh combinations. On the original meshes the predicted and measured changes were 0.04448 and 0.04304 for the dipole, 0.36049 and 0.31359 for the Yagi, and 0.004992 and 0.005001 for the doublet. Magnitudes can vary substantially. At the selected Yagi the director slope ranges from −3.64 to −34.45 per metre.
* **Kernel transitions.** Of [120 central differences](evidence/derivatives.csv) for 60 slopes at two step sizes, 114 agreed with autograd within 0.001% relative to the slope magnitude. The other six involve the selected 4× doublet. The [28.4 MHz switch](switch.md) explains which perturbations cross the boundary and the observed error up to 3.84%. The frozen trajectory stayed on one side of that particular boundary.
* **Historical behavior.** All [150 comparisons](native.md) passed the unchanged criteria against the 1981 reconstruction and NEC2DX. Both confirmed all first and selected changes. We used the printed field magnitudes and powers to resolve the smallest doublet differences. These runs add no independent antenna families to the compatibility estimate.
* **Physical consistency.** The [free-space power audit](balance.md) checked both endpoints on every mesh. At 4×, changing the drive subdivision moved the selected Yagi's power deficit from 10.275% to 0.00455% while its +x directivity barely changed. A lossless free-space copy of the routed doublet radiated up to 23.4% excess power at the selected geometry on the training cuts. Removing the soil changes the problem. The actual ground calculation has no complete energy audit here.

**Recommendation.** Keep the [prototype](README.md) separate while settling the treatment of the physical feed. Preserve the drive extent, mesh, operating conditions and unrounded outputs with each decision. Use a fixed physical source and independent feed reference before choosing defaults for subdivision or automatic refinement. For a real station, specify which bands and directions must be protected and which impedances the tuner can handle before optimizing.
