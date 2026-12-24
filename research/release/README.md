# What still needs clearance for Antsolve

**The release candidate is for local evaluation.** The owner chose [Apache-2.0](../../LICENSE) for Antsolve’s code with a [project credit](../../NOTICE) and voluntary [research citation](../../CITATION.cff). Permission to redistribute third-party material remains a separate question.

| Decision for the owner | Applies to | What to record |
| --- | --- | --- |
| Which code can ship, and on what terms? | Both packages | Check the [25 implementation traces](history.md). Start with the ground contours, later helix and parser, and report text. Confirm the rights to project contributions including the supplied wire-integral derivation. Record the basis for reuse, required notices or replacement plan for each affected part. |
| Can the attributed antenna example ship to commercial users? | Source archive | Review the [DK7ZB dimensions, five decks and redesign](#decide-how-to-ship-the-14-element-yagi). Record permission, another basis for using the example, or a replacement. |
| Which measured data and plots can accompany the code? | Source archive and separate reports | Check the [figure and measurement sources](history.md#measurement-data-and-figures), including the terms of the sphere paper. Record the inputs retained and their credits. |
| Which files constitute this release? | Final artifacts | List the commit, expression, exact notice paths and hashes of the checked files. Recheck the final build after any change. Decide separately whether to distribute a repository, data bundle or report. |

For each decision keep the source and version, affected files, evidence, reviewer and date. No blanket conclusion follows from a numerical match or the absence of matching words.

## Check a candidate

The [build guide](../../docs/release.md#verify-a-build) gives the environment and full commands. With the candidate commit checked out, `PY` set to the build interpreter and a fresh `dist/` directory, run

```sh
unset PYTHONPATH SOURCE_DATE_EPOCH
make check-release PY="$PY"
"$PY" -S -m experiments.lab.notices.inventory dist .build/inventory --check --revision HEAD
```

Read `inventory.json` for both sets of license fields and SHA-256 digests, and `files.tsv` for individual members. The checked build must include the approved terms. Use archive-only inspection for older builds. When reviewing upstream material use the [independent source check](../../experiments/lab/notices/README.md#review-the-code-history) with the pinned private inputs. Finish by [matching the tested wheel to the historical replay](../../docs/release.md#match-the-historical-replay-to-the-wheel).

## What actually ships

These two archived builds both carry version `0.1.0rc2`. Their hashes and contents differ. For rc3, use the inventory saved alongside the actual candidate.

| Checked inputs | Package files common to both archives | Wheel members | Source members | Tracked source members |
| --- | ---: | ---: | ---: | ---: |
| [Field build at `0e0ff92`](../../experiments/lab/notices/inventory.json) | 152 | 157 | 272 | 264 |
| [Fixture build at `0927cc7`, compared with `af2418a`](../../experiments/lab/notices/fixture.json) | 189 | 194 | 337 | 329 |

All shared bytes agreed within each pair. The fixture build shipped 169 Python files, 12 C++ files and eight headers, with five wheel metadata entries. The ten NEC inputs are confined to the source archive. Both source archives had eight generated packaging files. Neither pair declared license terms or included a standalone license or notice file.

Both declare NumPy and PyTorch as dependencies. Neither bundles them, PyNEC, a Fortran solver, a compiled binary, the historical archives, the NEC-5 manual or the research collections. The [surface loader](../../antsolve/solvers/joint/_native.py) builds local source on demand. SciPy serves an optional benchmark in the source archive. A public Git repository, bundled environment or installer would have a different inventory. In particular, the [model collection](../../compatibility/models/README.md#sources-and-interpretation) has its own reuse questions.

## Resolve the code question by file

The [original study](../sources.md#implementation-provenance) records direct consultation of source code. It makes no claim of a clean-room rewrite. The useful question is which portions, if any, carry forward other authors' expression. U.S. guidance distinguishes that question from mathematical methods, algorithms and functional conventions. See [Copyright Office Circular 61](https://www.copyright.gov/circs/circ61.pdf) and [17 USC §§101–103](https://www.copyright.gov/title17/92chap1.html). Wording searches can locate passages for review but cannot identify a translation of control flow.

1. **Check the traced implementation.** The [manual comparison](history.md) connects the packaged wire kernels, parser, reports, ground corrections and selected extensions to specific earlier revisions and reference passages. Both wire solvers use some of the same routines.
2. **Record the outcome per affected component.** Identify the source and revision, local paths, any adapted passages, rationale, required notices and reviewer. Where an implementation uses only independently expressed methods and verified behavior, record that evidence. Where it retains covered expression, verify the grant and applicable conditions, obtain appropriate permission, or replace the affected code from documented equations and behavioral tests. Recheck compatibility after a replacement. Include any externally supplied contributions in the owner review, such as the [wire-integral derivation](../../experiments/integration/lines.md). Its reference evaluator stays outside the builds.
3. **Distinguish the comparison tool from the code consulted.** Both [GPLv2 §0](https://github.com/tmolteno/necpp/blob/507341f6624b85aae79e3abc978d0f9ff32ddc60/COPYING#L54-L68) and [GPLv3 §2](https://spdx.org/licenses/GPL-3.0-only.html) address running a program and whether its output contains covered material. Using a comparator alone gives no basis for assigning its license to Antsolve. For any covered adaptations, review license compatibility, preservation of notices, dated changes, terms for the combined work and source availability under the applicable version. See [GPLv2 §§1–3](https://spdx.org/licenses/GPL-2.0-or-later.html) and [GPLv3 §§4–6](https://spdx.org/licenses/GPL-3.0-only.html).

### NEC2++ and PyNEC

The [rc3 comparison](history.md#nec2-in-the-antsolve-packages) found no bundled NEC2++ files or identifiable translation of a distinctive NEC2++ routine. The four C++ files named in the study carry Timothy C. A. Molteno's copyright notice and GPL version 2 **or later**. See the pinned [geometry](https://github.com/tmolteno/necpp/blob/507341f6624b85aae79e3abc978d0f9ff32ddc60/src/c_geometry.cpp#L1-L16), [context](https://github.com/tmolteno/necpp/blob/507341f6624b85aae79e3abc978d0f9ff32ddc60/src/nec_context.cpp#L1-L16), [results](https://github.com/tmolteno/necpp/blob/507341f6624b85aae79e3abc978d0f9ff32ddc60/src/nec_results.h#L1-L16) and [pattern writer](https://github.com/tmolteno/necpp/blob/507341f6624b85aae79e3abc978d0f9ff32ddc60/src/nec_radiation_pattern.cpp#L1-L16). The [license file](https://github.com/tmolteno/necpp/blob/507341f6624b85aae79e3abc978d0f9ff32ddc60/COPYING) supplies the GPLv2 text.

All four files match their counterparts inside the [PyNEC 2.4.1 source archive](https://pypi.org/project/PyNEC/2.4.1/#files) byte for byte. The PyPI Linux x86-64 wheel contains the exact native module hash [measured in the study](../../benchmarks/environment.json). Its metadata says `GPL-3.0-only`, while its own `LICENCE.txt` contains GPLv2 text, also present in the source archive. Treat the metadata discrepancy as a question for the maintainer if relying on that distribution's permissions. The comparison does not establish the historical checkout used by the author or reproduce the upstream build.

### Original Fortran and later ports

Burke, Miller and Poggio [describe open distribution before NEC-3](https://digital.library.unt.edu/ark:/67531/metadc882837/). The [NTIA 2009 technical progress report](https://its.ntia.gov/publications/download/tpr-2009.pdf#page=72) describes NEC-2 as public domain in a simulation study. It does not identify the source revision or address rights in later ports. The [January 1981 code](../../compatibility/printed/README.md) opens with a government sponsorship and warranty disclaimer. The [project preface](https://nec2.org/other/nec2prt1.pdf#page=3) identifies contract work. Avoid inferring a blanket grant from sponsorship, an archive download or silence in a notice. See [17 USC §§101 and 105](https://www.copyright.gov/title17/92chap1.html) and the [historical notice rules in §405](https://www.copyright.gov/title17/92chap4.html). If the review identifies expression that needs permission, [LLNL Software Licensing](https://softwarelicensing.llnl.gov/contact-support) can be asked about UCID-18834 Part II and the relevant routines.

Check later changes against their own authorship. The [Unix variant](https://github.com/yeti01/nec2/blob/b91085ea98bdaf1fbdc43a7c97f0d0fcc2225396/README.md) records changes after 1981. In [its timing routine](https://github.com/yeti01/nec2/blob/b91085ea98bdaf1fbdc43a7c97f0d0fcc2225396/nec2dxs.f#L8863-L8894) and [NEC2DX](../../compatibility/fortran/README.md#source-families) lines 8198–8199, the Regents of the University of California notice appears inside `STOPWTCH` (1990, 1992). Antsolve times work with Python's `process_time` in [system.py](../../antsolve/system.py) and [writer.py](../../antsolve/writer.py). The timing notice alone says nothing about permission for the earlier electromagnetic kernels.

## Decide how to ship the 14-element Yagi

Martin Steyer [asks for permission for commercial use of his designs](https://dk7zb.darc.de/). The source archive reconstructs the [14-element design using the 4 mm column](https://dk7zb.darc.de/PVC-Yagis/14-Ele-70cm.htm) with a [12 mm feed span](https://dk7zb.darc.de/PVC-Yagis/PVC-details.htm). It reproduces the dimensions in [Python](../../examples/yagi_rejection.py), a [NEC deck](../../examples/yagi-dk7zb.nec) and a [cut table](../../docs/yagi.md#cut-list). No copy of those dimensions appears in the wheel. The applicability of the author's statement to numerical simulation examples and downstream use is unresolved.

Ask whether the attributed numerical example, modified geometries and simulations may be distributed, modified and redistributed, including commercially, under the proposed terms. Distinguish software examples from manufacturing antennas. If replacing the example, trace the four optimized decks (`default`, `redesign`, `robust`, `margin`), `yagi_tolerances.py`, `benchmarks/yagi_search.py`, `benchmarks/results/yagi_*` and the rejection and build plots. Reproduce any new README and validation claims. The [three-element trim example](../../examples/trim_yagi.py) and its two decks have separate starting dimensions.

## Package the decision

The [build configuration](../../pyproject.toml) declares `Apache-2.0`, `LICENSE` and `NOTICE`. The [release contract](../../tests/release_terms.py) records those expectations independently. It checks [metadata 2.4 or later](https://packaging.python.org/en/latest/specifications/core-metadata/#license-expression), the declared paths in the [source archive](https://packaging.python.org/en/latest/specifications/source-distribution-format/) and matching bytes under [wheel `.dist-info/licenses/`](https://packaging.python.org/en/latest/specifications/binary-distribution-format/). Repeat the checks on the final pair. Publication remains a separate owner action.
