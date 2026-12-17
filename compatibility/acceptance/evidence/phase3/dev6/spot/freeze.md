# NEC-Neo dev6 compatibility baseline

The local annotated Git tag `compatibility-dev6` fixes the candidate, comparison code and rules for future regression checks. Development can continue on `main`. This checkpoint makes no release or API guarantee.

The [SHA-256 list](../baseline.sha256) covers the wheel, both solvers and SOMNEC generators, build records, reader, tolerances, scoring policy, settings, earlier regression inputs, reference indices, decisions and this spot check. Its digest is `77c772d067b54b09eeb112c04e87bef4fdddec0d4147de6fa7ae3d94b8b40bf6`. The [candidate](../README.md#candidate) and scoring code are unchanged from `1acd5c0`. The only capture change adds the [plan digest](plan.json) to the approved input list. Use the [same single-threaded environment](../first/settings.json). From the workspace root with the pinned artifacts available, run

```sh
sha256sum --strict --check compatibility/acceptance/evidence/phase3/dev6/baseline.sha256
```

Keep the two [prior regression sets](../README.md) separate. Check which individual cases changed, since gains can hide regressions in a total.

## One small check on previously unscored programs

[Registered selection](selection.json) SHA-256 `32272844f63475a58da10e5f40bc47ac7f985d395a8fdca8568773727e69e1c0`. One attempt per model and reader. Require agreement on behavior, numerical results, layout and file effects in both profiles under the [rules](../../../../qualification.md). Count any missing or unverified result as a failure. No tuning or substitutions. Five models provide a spot check only. They cannot establish a 99% rate.

The [audit](audit.json) records the original URLs, credits, hashes, sizes, serialization and bounds for each program. Four are from the [DL5SAY collection in OpenNEC](https://github.com/maurymarkowitz/OpenNEC/tree/8ae388e305db7d1b1e2d0f4075e449e022793405/examples/DL5SAY%20collection), outside its earlier golden test directory. One is from [W8IO's library](https://www.w8io.com/nec-mininec.htm). Source files and listings remain local. Use the linked originals for independent review.

| File | Reason to include |
| --- | --- |
| DIP_7.NEC | I2KFX straight dipole at 7.05 MHz, four pattern requests |
| dip_curv_6m.nec | Twelve connected wire sections, unit scaling, 144.3 MHz |
| MYGP.NEC | Elevated vertical with four radials over lossy soil |
| SKYWIRE.NEC | Translated square loop, 12 m over perfect ground |
| 28DX.NEC | Eight-element Yagi, two five-frequency sweeps |

Selection used static checks only. The [earlier input checks](../../../../fresh.md) compared original and serialized bytes, ordered records, geometry, physical inputs and scaled wire layouts with development and both historical samples. We retained numerical card order, replaced comments with one title and checked historical resource limits. We left out two overlapping designs, a larger log-periodic sweep outside those limits and symbolic 4nec2 programs. We chose one Yagi and one vertical to keep the check small.
