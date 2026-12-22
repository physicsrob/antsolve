# Independent build replay on the same host

The replay started with the source, descriptions and empty output directories. Both runs used the same dependency installations and machine. This tests reproducibility and sensitivity to timing noise. The two runs share the same reference engine.

- 184 identical deck files plus the identical SHA-256 inventory.
- 64 snapshots with 832 of 832 arrays exactly equal.
- 61 CSV tables with 92,582 of 92,598 non-timing fields identical as strings.

All compared arrays and scalar values pass the numerical tolerances in [the checker](../experiments/replay.py). It excludes named timing and process memory columns from the equality test. It still checks operation counts, retained tensor storage, model parameters and solver diagnostics. Separate startup, core throughput and frequency timing studies in the research folder fall outside this replay.

The largest change between runs in the maximum pattern error across `reuse.csv` and `whole_sweep.csv` was 0 dB. This column allows 1e−10 dB absolute variation between runs. The separate accuracy limit per run is 1e−6 dB. See the [tolerance notes](reproduce.md).

| End-to-end workload | First baseline / candidate (ms) | First speedup | Replay baseline / candidate (ms) | Replay speedup |
| --- | --- | --- | --- | --- |
| Native N = 1024 | 390.9 / 88.7 | 4.41× | 427.0 / 95.9 | 4.45× |
| Native N = 4096 | 17025.9 / 3767.0 | 4.52× | 17843.9 / 4096.7 | 4.36× |
| 101 terminations, reused PyNEC vs batch including setup | 47.5 / 10.5 | 4.53× | 50.5 / 10.9 | 4.62× |
| Reuse vs PyNEC through currents | 910.5 / 76.1 | 11.97× | 920.3 / 76.7 | 12.00× |
| Reuse vs full LAPACK through currents | 718.4 / 76.1 | 9.45× | 722.9 / 76.7 | 9.43× |
| Reuse vs PyNEC through fields | 1043.4 / 203.4 | 5.13× | 1053.7 / 204.0 | 5.16× |
| Reuse vs full LAPACK through fields | 870.2 / 203.4 | 4.28× | 853.9 / 204.0 | 4.19× |
| PyNEC / PyTorch operator, 1,024 irregular, 1 PyTorch thread | 397.1 / 167.1 | 2.38× | 421.3 / 201.5 | 2.09× |
| PyNEC / PyTorch operator, 1,024 irregular, 4 PyTorch threads | 397.1 / 52.1 | 7.63× | 421.3 / 53.3 | 7.90× |
| PyTorch tensor / operator, 1,024 regular, 4 workers | 645.5 / 49.3 | 13.10× | 676.0 / 51.7 | 13.07× |
| PyTorch tensor / operator, 1,024 irregular, 4 workers | 649.5 / 52.1 | 12.48× | 765.5 / 53.3 | 14.35× |
| Direct / PyTorch operator, 1,024 irregular, 4 fill + 1 solve | 93.7 / 95.3 | 0.98× | 98.2 / 107.4 | 0.91× |
| 101 terminations, reused PyNEC vs PyTorch operator including setup | 47.8 / 4.2 | 11.27× | 47.2 / 4.4 | 10.76× |
| Five spacings, 77 fixed segments, fields vs PyNEC | 126.2 / 119.3 | 1.06× | 111.6 / 105.2 | 1.06× |
| Five spacings, 77 fixed segments, fields vs full LAPACK | 125.0 / 119.3 | 1.05× | 109.6 / 105.2 | 1.04× |
| Five spacings, 1,025 fixed segments, currents vs PyNEC | 4864.6 / 1086.5 | 4.48× | 4519.0 / 1012.9 | 4.46× |
| Five spacings, 1,025 fixed segments, currents vs full LAPACK | 3867.3 / 1086.5 | 3.56× | 3547.0 / 1012.9 | 3.50× |
| Five spacings, 1,025 fixed segments, fields vs PyNEC | 5189.1 / 1699.5 | 3.05× | 5511.5 / 1757.6 | 3.14× |
| Five spacings, 1,025 fixed segments, fields vs full LAPACK | 4338.2 / 1699.5 | 2.55× | 4519.7 / 1757.6 | 2.57× |

Native runs use four workers during matrix fill, followed by a single-threaded dense solve. The circuit sweep uses the log-periodic antenna in example 5. The reflector reuse rows are the 1,025 + 41 segment example with Sommerfeld–Norton ground and five spacings. Timings vary with scheduling, CPU frequency and other work on the host. See [the methodology](performance.md).

The PyTorch rows are CPU-only. The direct path calls the same compiled fill and uses NumPy for the solve. The regular tensor row evaluates every pair. [The PyTorch study](pytorch.md) also times the regular-array shortcut and checks the cost of computing gradients.

The five-spacing rows are measured wall times for the entire sequence with no factors prepared in advance. Each time is the median of three runs. The 77-segment environment is in free space with an 11-segment driver. The 1,025-segment environment is above soil with a 41-segment driver.

Both solver-free archives were byte-identical across builds.

- [antsolve-decks.zip](../benchmarks/antsolve-decks.zip) SHA-256 `9d651ad69f0bfab268bdedba76470202cbe45f8ff70735146b6e3b70a8da286a`
- [nbs-688.zip](../benchmarks/nbs-688.zip) SHA-256 `acaaee9cb3528369f77e57cf84efe0707e63acd7584c90d8ce4f77285c4b013b`
