# How fast would a PyTorch backend be?

**For small, single-frequency impedance and current requests, expect PyNEC to win. For full patterns, larger arrays and repeated queries, I would choose PyTorch with a small extension.** The same dipole can reverse that comparison when the caller asks for different outputs.

## What happens on familiar antennas?

The [59 supported core models](../benchmarks/inventory.csv) have a median of 31 segments. We ran every one of them through currents and then again with patterns. The PyTorch backend used one model, with a registered CPU assembly operation on 39 ordinary free-space cases and ordinary tensors on the other 20. No case was routed by its observed speed. The five GN 2 cases remain outside this comparison.

| Execution | Faster than PyNEC through currents | Median speed ratio | Faster than PyNEC with patterns | Median speed ratio |
| --- | ---: | ---: | ---: | ---: |
| Ordinary PyTorch, 1 thread | 0 / 59 | 0.088× | 28 / 59 | 0.93× |
| Ordinary PyTorch, 4 threads | 0 / 59 | 0.087× | 49 / 59 | 1.36× |
| PyTorch with selective acceleration, 1 thread | 2 / 59 | 0.20× | 36 / 59 | 1.33× |
| PyTorch with selective acceleration, 4 threads | 4 / 59 | 0.22× | 55 / 59 | 2.07× |

Each ratio is the PyNEC time divided by the corresponding PyTorch time. A number above one favors PyTorch. PyNEC ran single-threaded. The single-thread rows separate algorithm choices from the opportunity to use more cores. We took one median per case, then the median of those ratios so the large reflector cannot dominate. The cases share families and are not a statistical sample of all users' jobs.

| Antenna, milliseconds | PyNEC through currents | Torch through currents | PyNEC with fields | Torch with fields |
| --- | ---: | ---: | ---: | ---: |
| [Loaded manual dipole](../benchmarks/models/manual1_loaded.nec) | 0.12 | 0.74 | 8.63 | 1.99 |
| [Half-wave dipole](../benchmarks/models/half.nec) | 0.26 | 0.72 | 10.51 | 3.34 |
| [Phased pair](../benchmarks/models/phased.nec) | 0.68 | 0.86 | 14.08 | 7.87 |
| [Yagi](../benchmarks/models/yagi.nec) | 1.35 | 1.17 | 17.33 | 10.90 |
| [Inverted V](../benchmarks/models/inverted_v.nec) | 0.69 | 5.73 | 9.29 | 10.47 |
| [Monopole](../benchmarks/models/monopole.nec) | 0.18 | 5.81 | 5.54 | 7.83 |
| [Horizontal, perfect ground](../benchmarks/models/horizontal_g1.nec) | 0.92 | 6.32 | 10.46 | 11.21 |
| [Horizontal, simple soil](../benchmarks/models/horizontal_g0.nec) | 1.00 | 6.72 | 10.61 | 12.94 |
| [Small reflector](../benchmarks/models/reflector_small.nec) | 2.55 | 1.46 | 22.25 | 13.32 |
| [Free-space reflector](../benchmarks/models/reflector_free.nec) | 509.61 | 66.32 | 650.68 | 129.91 |

Torch here uses the four-thread selective path. The last two columns include the whole solve, both complex field components, total gain and a sampled gain integral. The gain in throughput comes in part from evaluating many directions at once. All four pattern losses were above ground, where the operator does not apply and the image adds work. The regular free-space and half-space grids have 3,660 and 1,860 directions respectively. A single requested look direction is a different workload.

The [driver](../experiments/tensor/public_speed.py) starts from the same in-memory model, creates a fresh plan or context on every call, and returns host arrays. It excludes parser, text output and import time. It checks the numerical outputs of every run. The PyNEC API can perform additional work internally, including calculating pattern quantities beyond the ones exported. The [510 timing rows](public_speed.csv) contain medians, minima, maxima and error maxima. After a warm-up the paths rotated through five, six or ten trials each. In 53 of the 55 pattern wins every timed four-thread PyTorch run beat every PyNEC run on that case. The largest relative impedance and combined field errors were below 3.5e−10. Total gain differed by at most 2.50e−8 dB within 60 dB of peak.

## What if the request is a frequency sweep?

We gave PyNEC a single 201-point FR card and retrieved the complex impedance at each frequency. We also solved every frequency separately for a reference check. The [PyTorch batch](../experiments/tensor/frequency.py) includes constructing the plan, evaluating frequency-dependent wire interactions, solving and returning the same ordered impedance series. Time is for the whole batch in milliseconds. Both use the historical quadrature rule.

| Antenna | PyNEC FR | Torch all pairs, 4 | Torch offsets, 1 | Torch offsets, 4 | Torch operator, 4 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Dipole, 21 | 28.09 | 107.71 | 21.31 | 20.65 | 21.43 |
| Dipole, 51 | 131.10 | 246.54 | 70.37 | 42.74 | 46.18 |
| Dipole, 101 | 453.25 | 795.96 | 282.67 | 136.61 | 119.88 |
| Yagi, 63 | 228.14 | 576.14 | — | — | 61.59 |
| Horizontal, 41, perfect ground | 162.02 | 454.09 | 53.87 | 42.59 | — |
| Horizontal, 41, simple soil | 162.77 | 473.95 | 55.77 | 44.03 | — |
| Inverted V, 34, perfect ground | 113.63 | 330.38 | — | — | — |

The **offsets** columns use only ordinary PyTorch. On a uniform straight wire, pairs of segments with the same signed separation have the same bare interactions. A horizontal wire over a uniform plane preserves that symmetry for the image as well. Compute those values once per frequency, then apply each segment’s own basis weights. The inverted V cannot use this shortcut. Its PyNEC sweep was about three times faster than the general four-thread tensor calculation.

The [raw results](frequency.csv) include one-thread controls for every method. All-pairs batches contain 16 frequencies. The offsets and operator paths use up to 64. The comparison includes that batching choice. The extension fills one matrix per call. Every path solves at all 201 frequencies. The free-space band spans 250–350 MHz, horizontal cases 6.15–8.15 MHz and the inverted V 3.3–4.3 MHz. Each series had one warm-up and three, five or seven timed trials in rotated order. The largest pointwise relative impedance difference from the individual reference solves was below 3e−9.

## What would I build?

- Keep ordinary tensor code for the mathematics, batch dimensions and gradients. Isolate the expensive general assembly loop as [one optional PyTorch operator](pytorch.md). On the irregular 1,024-segment case the operator cut four-thread time through currents from 649 to 52 ms. PyNEC took 397 ms. A [second run](replay.md) gave 766, 53 and 421 ms. These CPU results establish no GPU crossover.
- Make repeated queries part of the API. On [the manual log-periodic](../benchmarks/networks/free/manual5.nec), 101 terminations including 37 field directions took 47.81 ms in a reused PyNEC context, 14.66 ms in ordinary PyTorch and 4.24 ms with the extension including preparation. All used a single thread. For a fixed environment and moving driver, [a separate block experiment](performance.md) also found substantial savings.
- Preserve both ordinary and accelerated differentiation. Recomputing assembly in the backward pass reduced forward storage but made one complete [design step](pytorch.md) 7% slower.
- Assume a loaded process for these timings. [Fresh-process first solves](startup.csv) took 0.16 s for PyNEC, 1.79 s for plain Torch and 4.13 s for the operator path in this local environment without cached package bytecode. This matters for a script that launches one process per deck. Startup was measured separately and left untuned.

The [reproduction guide](reproduce.md) distinguishes the optional measurements here from the main clean replay. The host was an Intel Core Ultra 5 125H with CPU-only PyTorch and PyNEC 2.4.1. Small differences are sensitive to scheduling. The comparisons apply to the specified outputs and physics. External NEC programs and their report consumers need separate qualification.

